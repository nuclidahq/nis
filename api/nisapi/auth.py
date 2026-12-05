"""The login: GitHub OAuth for the users, then a session cookie (browser) or API keys (scripts).

The API does not keep passwords or GitHub tokens: GitHub says who the user is, then the API gives its own token.
Only the SHA-256 of each token is in the database. A request gives the token in the header
"Authorization: Bearer <token>" (API keys) or in the cookie nis_session (the browser, after the login).

    GET  /auth/github/login?next=/docs    go to GitHub, then back to next
    GET  /auth/github/callback            GitHub sends the user back here
    POST /auth/logout                     end the session
"""

import json
import secrets
from datetime import timedelta
from typing import Optional
from urllib.parse import urlencode

import httpx
from fastapi import APIRouter, HTTPException, Request, status
from fastapi.responses import RedirectResponse, Response
from fastapi.security import HTTPAuthorizationCredentials, HTTPBearer

from .config import Settings
from .store import Store

SESSION_COOKIE = "nis_session"
STATE_COOKIE = "nis_oauth_state"
TOKEN_PREFIX = "nis_"

GITHUB_AUTHORIZE = "https://github.com/login/oauth/authorize"
GITHUB_TOKEN = "https://github.com/login/oauth/access_token"
GITHUB_USER = "https://api.github.com/user"

# for /docs: the "Authorize" button takes an API key
bearer = HTTPBearer(auto_error=False, description="an API key (POST /v1/keys), or log in at /auth/github/login")


def new_token() -> str:
    return TOKEN_PREFIX + secrets.token_urlsafe(32)


def _unauthorized(message: str = "log in first: /auth/github/login, or give an API key"):
    return HTTPException(status.HTTP_401_UNAUTHORIZED, message, headers={"WWW-Authenticate": "Bearer"})


def token_of(request: Request, credentials: Optional[HTTPAuthorizationCredentials]) -> Optional[str]:
    if credentials is not None:
        return credentials.credentials
    return request.cookies.get(SESSION_COOKIE)


def may_use(settings: Settings, store: Store, github_id: int, login: str) -> bool:
    """If the GitHub user can use the server: all users (no invites), the allow list, or an invite."""
    return settings.open or settings.allowed(github_id, login) or store.invited(github_id, login)


def forbidden(login: str) -> HTTPException:
    return HTTPException(status.HTTP_403_FORBIDDEN,
                         f"the GitHub user {login} has no invite to this server: ask the administrator")


def _safe_next(path: Optional[str]) -> str:
    """Only a path of this server (no open redirect to another site)."""
    if not isinstance(path, str) or not path.startswith("/") or path.startswith("//") or "\\" in path:
        return "/docs"
    return path


def make_router(settings: Settings, store: Store, transport: Optional[httpx.AsyncBaseTransport] = None) -> APIRouter:
    """The /auth routes. transport: for the tests, a fake GitHub."""
    router = APIRouter(prefix="/auth", tags=["login"])

    def base_url(request: Request) -> str:
        # NIS_PUBLIC_URL (needed for the login), not the Host header of the request
        return (settings.public_url or str(request.base_url)).rstrip("/")

    def secure(request: Request) -> bool:
        return base_url(request).startswith("https://")

    def configured():
        if not settings.login_configured:
            raise HTTPException(status.HTTP_503_SERVICE_UNAVAILABLE,
                                "the GitHub login is not configured (NIS_GITHUB_CLIENT_ID, NIS_GITHUB_CLIENT_SECRET)")

    @router.get("/github/login", summary="Log in with GitHub")
    def login(request: Request, next: Optional[str] = None):
        configured()
        state = secrets.token_urlsafe(24)
        query = urlencode({"client_id": settings.github_client_id, "state": state,
                           "redirect_uri": f"{base_url(request)}/auth/github/callback"})
        response = RedirectResponse(f"{GITHUB_AUTHORIZE}?{query}", status_code=status.HTTP_302_FOUND)
        # the state stops a login that this browser did not start (CSRF)
        response.set_cookie(STATE_COOKIE, json.dumps({"state": state, "next": _safe_next(next)}), max_age=600,
                            httponly=True, secure=secure(request), samesite="lax", path="/auth")
        return response

    @router.get("/github/callback", include_in_schema=False)
    async def callback(request: Request, code: Optional[str] = None, state: Optional[str] = None,
                       error: Optional[str] = None):
        configured()
        try:
            saved = json.loads(request.cookies.get(STATE_COOKIE, ""))
        except ValueError:
            saved = None
        if not isinstance(saved, dict):
            saved = {}
        if error:
            raise HTTPException(status.HTTP_400_BAD_REQUEST, f"GitHub login: {error[:100]}")
        if not code or not state or not secrets.compare_digest(state, str(saved.get("state", ""))):
            raise HTTPException(status.HTTP_400_BAD_REQUEST, "the login is not valid or too old: log in again")

        gh = await _github_user(code, base_url(request))
        # the GitHub token is not kept: the API uses it only to know the user

        if not may_use(settings, store, gh["id"], gh["login"]):
            raise forbidden(gh["login"])
        store.use_invite(gh["id"], gh["login"])

        text = lambda v: v[:200] if isinstance(v, str) else None  # noqa: E731
        user = store.github_user(gh["id"], gh["login"][:100], text(gh.get("name")), text(gh.get("avatar_url")))
        token = new_token()
        lifetime = timedelta(days=settings.session_days)
        store.add_token(user["id"], token, "session", lifetime=lifetime)
        response = RedirectResponse(_safe_next(saved.get("next")), status_code=status.HTTP_302_FOUND)
        response.set_cookie(SESSION_COOKIE, token, max_age=int(lifetime.total_seconds()), httponly=True,
                            secure=secure(request), samesite="lax")
        response.delete_cookie(STATE_COOKIE, path="/auth")
        return response

    async def _github_user(code: str, base: str) -> dict:
        """The GitHub user of the code that GitHub gave to the callback."""
        bad = HTTPException(status.HTTP_400_BAD_REQUEST, "GitHub did not accept the login: log in again")
        try:
            async with httpx.AsyncClient(transport=transport, timeout=15) as client:
                r = await client.post(GITHUB_TOKEN, headers={"Accept": "application/json"},
                                      data={"client_id": settings.github_client_id,
                                            "client_secret": settings.github_client_secret, "code": code,
                                            "redirect_uri": f"{base}/auth/github/callback"})
                body = r.json() if r.status_code == 200 else {}
                access = body.get("access_token") if isinstance(body, dict) else None
                if not isinstance(access, str) or not access:
                    raise bad
                r = await client.get(GITHUB_USER, headers={"Authorization": f"Bearer {access}",
                                                           "Accept": "application/vnd.github+json",
                                                           "User-Agent": "nis-api"})
                gh = r.json() if r.status_code == 200 else None
        except (httpx.HTTPError, ValueError):
            raise HTTPException(status.HTTP_502_BAD_GATEWAY, "no answer from GitHub: log in again")
        if (not isinstance(gh, dict) or not isinstance(gh.get("id"), int)
                or not isinstance(gh.get("login"), str) or not gh["login"]):
            raise HTTPException(status.HTTP_502_BAD_GATEWAY, "GitHub did not give the user")
        return gh

    @router.post("/logout", status_code=status.HTTP_204_NO_CONTENT, summary="End the session of this browser")
    def logout(request: Request):
        token = request.cookies.get(SESSION_COOKIE)
        if token:
            store.delete_token(token)
        response = Response(status_code=status.HTTP_204_NO_CONTENT)
        response.delete_cookie(SESSION_COOKIE)
        return response

    return router
