"""The queue of runs: a pool of worker processes (NIS_WORKERS), each with the nuclear data in memory.

The database keeps the state of each run. After a restart of the API, the queued runs go in the queue again, and
the runs that were running fail (a run that stopped the server would stop it again at each start).

If a worker process stops (no memory, or a run longer than NIS_RUN_TIMEOUT), the pool stops all its processes:
the run that was the cause fails, the other running runs are run one more time, and the queued runs go to a new
pool. If the workers can not start (e.g. no memory for the data), the runs fail with the reason, and /health says it.

The callbacks of the futures only put an event in a queue, and one thread (the supervisor) does the work: a callback
runs in a thread of the pool, so it must not wait for a lock (that thread can hold a lock of the pool).
"""

import dataclasses
import logging
import multiprocessing
import queue
import threading
from concurrent.futures import Future, ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool
from datetime import timedelta
from typing import Optional

from . import worker
from .config import Settings
from .store import Store, now

log = logging.getLogger("nisapi.runner")

# a new pool after this number of pools that stopped with no run done: then the workers can not start
MAX_BROKEN_POOLS = 3


class Runner:
    def __init__(self, settings: Settings, store: Store):
        self.settings = settings
        self.store = store
        self._lock = threading.RLock()
        self._pool: Optional[ProcessPoolExecutor] = None
        self._futures: dict[str, Future] = {}
        self._retried: set[str] = set()
        self._broken = 0
        self.ready = False
        self.error: Optional[str] = None
        self._events: queue.Queue = queue.Queue()
        self._supervisor: Optional[threading.Thread] = None

    def _event(self, handler, *args):
        """A callback for a future: the supervisor calls handler(*args, future)."""
        return lambda future: self._events.put((handler, args, future))

    def _loop(self):
        while True:
            item = self._events.get()
            if item is None:
                return
            handler, args, future = item
            try:
                handler(*args, future)
            except Exception:
                log.exception("error in the queue of runs")

    def _new_pool(self) -> ProcessPoolExecutor:
        # spawn: a new python for each worker (fork is not safe in a process with threads)
        pool = ProcessPoolExecutor(max_workers=self.settings.workers, mp_context=multiprocessing.get_context("spawn"),
                                   initializer=worker.init,
                                   # the workers do not need the secret of the login
                                   initargs=(dataclasses.replace(self.settings, github_client_secret=""),))
        # start all the workers now (else the first run after a start reads the data), and see if they start
        for _ in range(self.settings.workers):
            pool.submit(worker.ping).add_done_callback(self._event(self._pinged, pool))
        return pool

    def start(self):
        self._supervisor = threading.Thread(target=self._loop, name="nis-runner", daemon=True)
        self._supervisor.start()
        failed = self.store.fail_running("the server stopped during the run: submit it again")
        if failed:
            log.warning("%d runs were running when the server stopped: they failed", failed)
        with self._lock:
            self._pool = self._new_pool()
        for run_id in self.store.queued():
            self.submit(run_id)

    def stop(self):
        with self._lock:
            pool, self._pool = self._pool, None
        if pool is not None:
            pool.shutdown(wait=True, cancel_futures=True)
        if self._supervisor is not None:
            self._events.put(None)
            self._supervisor.join(timeout=30)
            self._supervisor = None

    @property
    def pending(self) -> int:
        return len(self._futures)

    def _pinged(self, pool: ProcessPoolExecutor, future: Future):
        if future.cancelled():
            return
        error = future.exception()
        if error is None:
            with self._lock:
                self._broken = 0
                self.ready = True
        elif not isinstance(error, BrokenProcessPool):
            # the worker started, but it can not read the data: no new pool, the runs fail with the reason
            self._fail_all(str(error))

    def _fail_all(self, error: str):
        with self._lock:
            if self.error is None:
                log.error("the workers can not start: %s", error)
            self.error = error
            self.ready = False
        for run_id in self.store.queued():
            self.store.finish(run_id, error=error)

    def submit(self, run_id: str):
        if self.error:
            self.store.finish(run_id, error=self.error)
            return
        for _ in range(2):
            with self._lock:
                if self._pool is None:
                    return  # stopped: the run stays queued, and runs after the next start
                pool = self._pool
                try:
                    future = pool.submit(worker.execute, run_id)
                except BrokenProcessPool:
                    future = None  # a worker stopped when there was no run: a new pool, then again
                else:
                    self._futures[run_id] = future
            if future is not None:
                future.add_done_callback(self._event(self._done, run_id, pool))
                return
            self._replace(pool)
            if self.error:
                self.store.finish(run_id, error=self.error)
                return
        log.error("run %s: no pool of workers, the run stays queued", run_id)

    def cancel(self, run_id: str):
        future = self._futures.get(run_id)
        if future is not None:
            future.cancel()

    def _done(self, run_id: str, pool: ProcessPoolExecutor, future: Future):
        with self._lock:
            if self._futures.get(run_id) is future:
                del self._futures[run_id]
        if future.cancelled():
            # deleted (no run in the database), or the pool was replaced or stopped: run it again if it is queued
            run = self.store.get(run_id)
            if run is not None and run["status"] == "queued":
                self.submit(run_id)
            return
        error = future.exception()
        if error is None:
            with self._lock:
                self._broken = 0
                self._retried.discard(run_id)
            return
        if not isinstance(error, BrokenProcessPool):
            log.error("run %s: %s", run_id, error)
            self.store.finish(run_id, error=self.error or "internal error (the details are in the log of the server)")
            return

        self._replace(pool)
        run = self.store.get(run_id)
        if run is None or run["status"] not in ("queued", "running"):
            return
        if run["status"] == "queued":
            self.submit(run_id)  # it did not start: run it in the new pool
            return
        timeout = self.settings.run_timeout
        if timeout > 0 and run["started_at"] is not None and now() - run["started_at"] >= timedelta(seconds=timeout):
            log.warning("run %s: longer than %g s, stopped", run_id, timeout)
            self.store.finish(run_id, error=f"the run took more than {timeout:g} s (the limit of this server)")
        elif run_id not in self._retried:
            # another run in the pool can be the cause: run it one more time
            log.warning("run %s: the worker process stopped, run it again", run_id)
            self._retried.add(run_id)
            self.store.requeue(run_id)
            self.submit(run_id)
        else:
            log.error("run %s: the worker process stopped two times", run_id)
            self._retried.discard(run_id)
            self.store.finish(run_id, error="the worker process stopped in the run (not enough memory?)")

    def _replace(self, broken: ProcessPoolExecutor):
        with self._lock:
            if self._pool is not broken or self._pool is None:
                return  # already replaced, or stopped
            self._broken += 1
            self.ready = False
            if self._broken > MAX_BROKEN_POOLS:
                self._pool = None
            else:
                log.warning("a worker process stopped: a new pool of workers")
                self._pool = self._new_pool()
        broken.shutdown(wait=False, cancel_futures=True)
        if self._pool is None:
            self._fail_all("the worker processes stop when they start (not enough memory for the nuclear data?)")
