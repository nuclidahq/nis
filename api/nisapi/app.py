"""The HTTP API of NIS.

Run it with one uvicorn process (the queue of runs is in it), and set the number of calculations at the same time
with NIS_WORKERS:

    uvicorn --factory nisapi.app:create_app --host 0.0.0.0 --port 8000

The users log in with GitHub (see auth.py), and each user sees only their own runs and keys.
The interactive documentation is at /docs.
"""

import logging
import os
import threading
from contextlib import asynccontextmanager
from datetime import timedelta
from typing import Optional

import httpx
import pynis
from fastapi import Depends, FastAPI, HTTPException, Query, Request, Response, Security, status
from fastapi.exceptions import RequestValidationError
from fastapi.responses import JSONResponse, RedirectResponse
from fastapi.security import HTTPAuthorizationCredentials

from . import __version__, auth, config
from .runner import Runner
from .schemas import MAX_BODY, Key, KeyCreate, KeyCreated, Library, Run, RunCreate, RunInput, RunList, Status, User
from .store import Store, next_month_start, now
from .worker import InputError, canonical_nuclides

NOT_FOUND = "no run with this id"
SAFE_METHODS = ("GET", "HEAD", "OPTIONS")


class BodyLimit:
    """Stop a request with a body larger than MAX_BODY (also a body with no Content-Length) with the status 413."""

    def __init__(self, app, limit: int = MAX_BODY):
        self.app, self.limit = app, limit

    def _too_large(self):
        return JSONResponse({"detail": f"the request body is larger than {self.limit} bytes"}, status_code=413)

    async def __call__(self, scope, receive, send):
        if scope["type"] != "http":
            return await self.app(scope, receive, send)
        length = dict(scope.get("headers") or []).get(b"content-length")
        if length is not None and (not length.isdigit() or int(length) > self.limit):
            return await self._too_large()(scope, receive, send)
        received, stopped = 0, False

        async def limited_receive():
            nonlocal received, stopped
            if stopped:
                return {"type": "http.disconnect"}
            message = await receive()
            if message["type"] == "http.request":
                received += len(message.get("body", b""))
                if received > self.limit:
                    # answer now, and tell the app that the client is gone
                    stopped = True
                    await self._too_large()(scope, receive, send)
                    return {"type": "http.disconnect"}
            return message

        async def guarded_send(message):
            if not stopped:  # after the 413, the app does not answer
                await send(message)

        try:
            await self.app(scope, limited_receive, guarded_send)
        except Exception:
            if not stopped:
                raise


def _check(settings: config.Settings, run: RunInput) -> RunInput:
    """The input with the NIS names of the nuclides, or a 422 error that says what is wrong."""
    try:
        nuclides = canonical_nuclides(run.nuclides)
    except InputError as e:
        raise RequestValidationError([{"type": "value_error", "loc": ("body", "input", "nuclides"), "msg": str(e)}])
    if run.spectrum is not None and settings.reaction_data is None:
        raise RequestValidationError([{"type": "value_error", "loc": ("body", "input", "spectrum"),
                                       "msg": "this library has no reaction data: give no spectrum (decay only)"}])
    return run.model_copy(update={"nuclides": nuclides})


def create_app(settings: Optional[config.Settings] = None,
               github_transport: Optional[httpx.AsyncBaseTransport] = None) -> FastAPI:
    """The app. github_transport: for the tests, a fake GitHub."""
    settings = settings or config.load()
    if settings.decay_data is None:
        raise RuntimeError(f"no decay data in {settings.data_dir}: set NIS_DATA_DIR or NIS_DECAY_DATA")
    if settings.login_configured and not settings.public_url:
        raise RuntimeError("set NIS_PUBLIC_URL (e.g. https://nis.example.com) for the GitHub login")
    # the worker processes get the environment of this process: they do not need the secret of the login
    os.environ.pop("NIS_GITHUB_CLIENT_SECRET", None)
    store = Store(settings.database_url)
    # the limits of a user are checked and the run is added in one step (else many requests at the same time pass)
    new_run_lock = threading.Lock()

    @asynccontextmanager
    async def lifespan(app: FastAPI):
        logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
        if not settings.login_configured:
            logging.getLogger("nisapi").warning("the GitHub login is not configured: only API keys work")
        runner = Runner(settings, store)
        runner.start()
        app.state.store, app.state.runner = store, runner
        try:
            yield
        finally:
            runner.stop()
            store.dispose()

    app = FastAPI(title="NIS API", version=__version__, lifespan=lifespan,
                  description="Nuclear inventory runs with NIS. Each server has the data of one library "
                              "(GET /v1/library). Log in at /auth/github/login, or give an API key.")
    app.add_middleware(BodyLimit)
    app.include_router(auth.make_router(settings, store, github_transport))

    def current_user(request: Request,
                     credentials: Optional[HTTPAuthorizationCredentials] = Security(auth.bearer)) -> dict:
        token = auth.token_of(request, credentials)
        user = store.user_for_token(token) if token else None
        if user is None:
            raise auth._unauthorized() if not token else auth._unauthorized("the session or the key is not valid")
        # the allow list and the invites can change after the login: check them for each request
        if not auth.may_use(settings, store, user["github_id"], user["login"]):
            raise auth.forbidden(user["login"])
        # the browser (cookie): a change must come from a page of this server (CSRF, also from another subdomain)
        if credentials is None and request.method not in SAFE_METHODS:
            origin = request.headers.get("origin")
            expected = settings.public_url or str(request.base_url).rstrip("/")
            if origin is not None and origin.rstrip("/") != expected:
                raise HTTPException(status.HTTP_403_FORBIDDEN, "the request comes from another site")
        return user

    @app.get("/", include_in_schema=False)
    def root():
        return RedirectResponse("/docs")

    @app.get("/health", tags=["server"])
    def health(request: Request):
        """ok, starting (the workers read the data) or error (503: the workers can not start)."""
        runner = request.app.state.runner
        if runner.error:
            return JSONResponse({"status": "error", "error": runner.error}, status_code=503)
        return {"status": "ok" if runner.ready else "starting", "pending": runner.pending}

    @app.get("/v1/library", response_model=Library, tags=["server"])
    def library():
        lib = settings.library
        return Library(label=lib.get("label", "custom"), decay=lib.get("decay"), reactions=lib.get("reactions"),
                       yields=lib.get("yields"), has_reaction_data=settings.reaction_data is not None,
                       has_fission_yields=settings.fission_yields is not None,
                       has_sf_yields=settings.sf_yields is not None, nis_version=pynis.__version__,
                       api_version=__version__, workers=settings.workers)

    # ---- the user and the API keys ----

    @app.get("/v1/me", response_model=User, tags=["user"])
    def me(user: dict = Depends(current_user)):
        active, day, month, stored = store.counts(user["id"])
        return User(**{k: user[k] for k in ("id", "login", "name", "avatar_url", "created_at")},
                    max_active_runs=settings.max_active_runs, max_runs_per_day=settings.max_runs_per_day,
                    max_runs_per_month=settings.max_runs_per_month, max_stored_runs=settings.max_stored_runs,
                    active_runs=active, runs_last_day=day, runs_this_month=month, month_ends_at=next_month_start(),
                    stored_runs=stored)

    @app.post("/v1/keys", response_model=KeyCreated, status_code=status.HTTP_201_CREATED, tags=["user"])
    def create_key(body: KeyCreate, user: dict = Depends(current_user)):
        """Make an API key for scripts. The answer has the key: the API does not show it again."""
        if settings.max_keys and store.count_keys(user["id"]) >= settings.max_keys:
            raise HTTPException(status.HTTP_409_CONFLICT,
                                f"you have {settings.max_keys} API keys, the limit: delete a key first")
        token = auth.new_token()
        lifetime = timedelta(days=body.expires_in_days) if body.expires_in_days else None
        key = store.add_token(user["id"], token, "key", name=body.name, lifetime=lifetime)
        return KeyCreated(**key, token=token)

    @app.get("/v1/keys", response_model=list[Key], tags=["user"])
    def list_keys(user: dict = Depends(current_user)):
        return store.keys(user["id"])

    @app.delete("/v1/keys/{key_id}", status_code=status.HTTP_204_NO_CONTENT, tags=["user"])
    def delete_key(key_id: str, user: dict = Depends(current_user)):
        if not store.delete_key(user["id"], key_id):
            raise HTTPException(status.HTTP_404_NOT_FOUND, "no key with this id")
        return Response(status_code=status.HTTP_204_NO_CONTENT)

    # ---- the runs of the user ----

    @app.post("/v1/runs", response_model=Run, status_code=status.HTTP_202_ACCEPTED, tags=["runs"])
    def create_run(body: RunCreate, request: Request, response: Response, user: dict = Depends(current_user)):
        """Queue a run. The answer is at once, with the status queued: get the run again for the result."""
        run = _check(settings, body.input)
        with new_run_lock:
            active, day, month, stored = store.counts(user["id"])
            if settings.max_active_runs and active >= settings.max_active_runs:
                raise HTTPException(status.HTTP_429_TOO_MANY_REQUESTS,
                                    f"you have {active} queued or running runs, the limit is "
                                    f"{settings.max_active_runs}: wait until one is finished",
                                    headers={"Retry-After": "10"})
            if settings.max_runs_per_day and day >= settings.max_runs_per_day:
                raise HTTPException(status.HTTP_429_TOO_MANY_REQUESTS,
                                    f"you have {day} new runs in the last 24 hours, the limit is "
                                    f"{settings.max_runs_per_day}", headers={"Retry-After": "3600"})
            if settings.max_runs_per_month and month >= settings.max_runs_per_month:
                reset = next_month_start()
                raise HTTPException(status.HTTP_429_TOO_MANY_REQUESTS,
                                    f"you have {month} new runs this month, the limit is "
                                    f"{settings.max_runs_per_month}: the count starts again at "
                                    f"{reset.isoformat()}",
                                    headers={"Retry-After": str(max(1, int((reset - now()).total_seconds())))})
            if settings.max_stored_runs and stored >= settings.max_stored_runs:
                raise HTTPException(status.HTTP_409_CONFLICT,
                                    f"you have {stored} runs, the limit is {settings.max_stored_runs}: "
                                    f"delete old runs first")
            run_id = store.create(user["id"], run.model_dump(mode="json"), library=settings.label, name=body.name)
        request.app.state.runner.submit(run_id)
        response.headers["Location"] = f"/v1/runs/{run_id}"
        return store.get(run_id, user["id"])

    @app.get("/v1/runs", response_model=RunList, tags=["runs"])
    def list_runs(limit: int = Query(50, ge=1, le=200), offset: int = Query(0, ge=0),
                  status: Optional[Status] = None, user: dict = Depends(current_user)):
        """Your runs, the newest first (with no input and no result: get one run for them)."""
        runs, total = store.list(user["id"], limit, offset, status)
        return RunList(runs=runs, total=total, limit=limit, offset=offset)

    @app.get("/v1/runs/{run_id}", response_model=Run, tags=["runs"])
    def get_run(run_id: str, user: dict = Depends(current_user)):
        run = store.get(run_id, user["id"])
        if run is None:
            raise HTTPException(status.HTTP_404_NOT_FOUND, NOT_FOUND)
        return run

    @app.delete("/v1/runs/{run_id}", status_code=status.HTTP_204_NO_CONTENT, tags=["runs"])
    def delete_run(run_id: str, request: Request, user: dict = Depends(current_user)):
        """Delete a run. A queued run does not start. A running run can not be deleted until it is finished."""
        run = store.get(run_id, user["id"])
        if run is None:
            raise HTTPException(status.HTTP_404_NOT_FOUND, NOT_FOUND)
        if run["status"] == "running":
            raise HTTPException(status.HTTP_409_CONFLICT, "the run is running: delete it when it is finished")
        store.delete(run_id, user["id"])
        request.app.state.runner.cancel(run_id)
        return Response(status_code=status.HTTP_204_NO_CONTENT)

    return app
