"""The queue of runs: a pool of worker processes (NIS_WORKERS), each with the nuclear data in memory.

The database keeps the state of each run, so after a restart of the API the queued and running runs are run again.
If a worker process stops (e.g. no memory), its run fails, and the runs that did not start go to a new pool.
"""

import dataclasses
import logging
import multiprocessing
import threading
from concurrent.futures import Future, ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool
from functools import partial

from . import worker
from .config import Settings
from .store import Store

log = logging.getLogger("nisapi.runner")


class Runner:
    def __init__(self, settings: Settings, store: Store):
        self.settings = settings
        self.store = store
        self._lock = threading.Lock()
        self._pool = None
        self._futures: dict[str, Future] = {}

    def _new_pool(self) -> ProcessPoolExecutor:
        # spawn: a new python for each worker (fork is not safe in a process with threads)
        return ProcessPoolExecutor(max_workers=self.settings.workers, mp_context=multiprocessing.get_context("spawn"),
                                   initializer=worker.init,
                                   # the workers do not need the secret of the login
                                   initargs=(dataclasses.replace(self.settings, github_client_secret=""),))

    def start(self):
        self._pool = self._new_pool()
        for run_id in self.store.unfinished():
            self.store.requeue(run_id)
            self.submit(run_id)

    def stop(self):
        with self._lock:
            pool, self._pool = self._pool, None
        if pool is not None:
            pool.shutdown(wait=True, cancel_futures=True)

    def submit(self, run_id: str):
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
                future.add_done_callback(partial(self._done, run_id, pool))
                return
            self._replace(pool)
        log.error("run %s: no pool of workers, the run stays queued", run_id)

    def cancel(self, run_id: str):
        future = self._futures.get(run_id)
        if future is not None:
            future.cancel()

    @property
    def pending(self) -> int:
        return len(self._futures)

    def _done(self, run_id: str, pool: ProcessPoolExecutor, future: Future):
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
            return
        if isinstance(error, BrokenProcessPool):
            self._replace(pool)
            run = self.store.get(run_id)
            if run is not None and run["status"] == "queued":
                self.submit(run_id)  # it did not start: run it in the new pool
                return
            log.error("run %s: the worker process stopped", run_id)
            self.store.finish(run_id, error="the worker process stopped (not enough memory?)")
        else:
            log.error("run %s: %s", run_id, error)
            self.store.finish(run_id, error=f"internal error: {type(error).__name__}: {error}")

    def _replace(self, broken: ProcessPoolExecutor):
        with self._lock:
            if self._pool is not broken or self._pool is None:
                return  # already replaced, or stopped
            log.warning("a worker process stopped: a new pool of workers")
            self._pool = self._new_pool()
        broken.shutdown(wait=False, cancel_futures=True)
