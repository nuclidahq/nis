"""Tests of the login, the API keys, the runs of each user, and the limits of each user (with a fake GitHub)."""

from urllib.parse import parse_qs, urlparse

import pytest
from fastapi.testclient import TestClient

from nisapi import auth
from nisapi.app import create_app
from nisapi.store import Store

from conftest import INPUT, bearer, fake_github, login, settings, start_login, wait


@pytest.fixture
def anon(tmp_path):
    """A client that is not logged in."""
    with TestClient(create_app(settings(tmp_path), fake_github())) as c:
        yield c


def test_login_logout(anon):
    login(anon, next="/v1/me")
    me = anon.get("/v1/me")
    assert me.status_code == 200, me.text
    assert me.json()["login"] == "alice" and me.json()["name"] == "Alice"
    assert anon.post("/auth/logout").status_code == 204
    assert auth.SESSION_COOKIE not in anon.cookies
    assert anon.get("/v1/me").status_code == 401


def test_login_redirect(anon):
    """After the login, the browser goes to next, only on this server."""
    for next, expected in (("/v1/me", "/v1/me"), (None, "/docs"), ("https://example.com/x", "/docs"),
                           ("//example.com/x", "/docs")):
        state = start_login(anon, next)
        r = anon.get("/auth/github/callback", params={"code": "code-alice", "state": state}, follow_redirects=False)
        assert r.headers["location"] == expected


def test_session_token_as_bearer(anon):
    """The session token also works in the header, and the session after the logout does not."""
    token = login(anon)
    anon.cookies.clear()
    assert anon.get("/v1/me").status_code == 401
    assert anon.get("/v1/me", headers=bearer(token)).json()["login"] == "alice"
    assert anon.get("/v1/me", headers=bearer("nis_not-a-token")).status_code == 401


def test_bad_login(anon):
    state = start_login(anon)
    for params in ({"code": "code-alice", "state": "other"},  # not the state of this browser
                   {"code": "code-alice"},
                   {"code": "code-unknown", "state": state},  # GitHub does not accept the code
                   {"error": "access_denied", "state": state}):
        r = anon.get("/auth/github/callback", params=params, follow_redirects=False)
        assert r.status_code == 400, params
    anon.cookies.clear()  # no state cookie: a login that this browser did not start
    r = anon.get("/auth/github/callback", params={"code": "code-alice", "state": state}, follow_redirects=False)
    assert r.status_code == 400
    assert anon.get("/v1/me").status_code == 401


def test_allowed_users(tmp_path):
    with TestClient(create_app(settings(tmp_path, allowed_users=frozenset({"alice"})), fake_github())) as c:
        state = start_login(c)
        r = c.get("/auth/github/callback", params={"code": "code-bob", "state": state}, follow_redirects=False)
        assert r.status_code == 403 and "bob" in r.text
        login(c, "code-alice")
        assert c.get("/v1/me").json()["login"] == "alice"


def test_login_not_configured(tmp_path):
    with TestClient(create_app(settings(tmp_path, github_client_id="", github_client_secret=""))) as c:
        assert c.get("/auth/github/login", follow_redirects=False).status_code == 503


def test_secure_cookies(tmp_path):
    """With an https public URL, the cookies are only for https, and GitHub sends the user back there."""
    s = settings(tmp_path, public_url="https://nis.example.com")
    with TestClient(create_app(s, fake_github())) as c:
        r = c.get("/auth/github/login", follow_redirects=False)
        query = parse_qs(urlparse(r.headers["location"]).query)
        assert query["redirect_uri"] == ["https://nis.example.com/auth/github/callback"]
        assert "secure" in r.headers["set-cookie"].lower()


def test_no_login(anon):
    """Only the health check, the library, the documentation and the login need no login."""
    for path in ("/health", "/v1/library", "/docs", "/openapi.json"):
        assert anon.get(path).status_code == 200, path
    for method, path in (("GET", "/v1/me"), ("GET", "/v1/runs"), ("POST", "/v1/runs"), ("GET", "/v1/runs/x"),
                         ("DELETE", "/v1/runs/x"), ("GET", "/v1/keys"), ("POST", "/v1/keys"),
                         ("DELETE", "/v1/keys/x")):
        r = anon.request(method, path, json={"input": INPUT} if method == "POST" else None)
        assert r.status_code == 401, (method, path)
        assert r.headers["www-authenticate"] == "Bearer"


def test_users_see_only_their_runs(anon):
    alice, bob = bearer(login(anon, "code-alice")), bearer(login(anon, "code-bob"))
    anon.cookies.clear()
    run_id = anon.post("/v1/runs", json={"name": "alice's run", "input": INPUT}, headers=alice).json()["id"]
    assert wait(anon, run_id, headers=alice)["status"] == "done"

    # bob: the run of alice is not there (not found, so bob does not know that it exists)
    assert anon.get(f"/v1/runs/{run_id}", headers=bob).status_code == 404
    assert anon.delete(f"/v1/runs/{run_id}", headers=bob).status_code == 404
    assert anon.get("/v1/runs", headers=bob).json()["total"] == 0

    # alice: the run is still there
    assert anon.get(f"/v1/runs/{run_id}", headers=alice).json()["name"] == "alice's run"
    assert anon.get("/v1/runs", headers=alice).json()["total"] == 1
    assert anon.delete(f"/v1/runs/{run_id}", headers=alice).status_code == 204


def test_api_keys(anon):
    session = bearer(login(anon, "code-alice"))
    bob = bearer(login(anon, "code-bob"))
    anon.cookies.clear()

    r = anon.post("/v1/keys", json={"name": "laptop"}, headers=session)
    assert r.status_code == 201, r.text
    key = r.json()
    assert key["token"].startswith("nis_") and key["expires_at"] is None
    assert anon.get("/v1/me", headers=bearer(key["token"])).json()["login"] == "alice"

    # the list does not show the key itself
    keys = anon.get("/v1/keys", headers=session).json()
    assert [k["id"] for k in keys] == [key["id"]] and "token" not in keys[0]
    assert anon.get("/v1/keys", headers=bob).json() == []

    # bob can not delete the key of alice, alice can
    assert anon.delete(f"/v1/keys/{key['id']}", headers=bob).status_code == 404
    assert anon.delete(f"/v1/keys/{key['id']}", headers=session).status_code == 204
    assert anon.get("/v1/me", headers=bearer(key["token"])).status_code == 401

    # a key that expires
    key = anon.post("/v1/keys", json={"name": "ci", "expires_in_days": 7}, headers=session).json()
    assert key["expires_at"] is not None
    assert anon.post("/v1/keys", json={"name": ""}, headers=session).status_code == 422


def test_expired_session(anon, tmp_path):
    token = login(anon)
    store = Store(settings(tmp_path).database_url)
    with store.engine.begin() as conn:
        from nisapi.store import now, tokens
        conn.execute(tokens.update().values(expires_at=now()))
    store.dispose()
    assert anon.get("/v1/me", headers=bearer(token)).status_code == 401


def test_limits(tmp_path):
    s = settings(tmp_path, max_active_runs=1, max_runs_per_day=3)
    with TestClient(create_app(s, fake_github())) as c:
        login(c)
        alice = c.get("/v1/me").json()
        assert (alice["max_active_runs"], alice["max_runs_per_day"]) == (1, 3)

        # a queued run of alice (not in the queue, so it stays queued): no other run at the same time
        store = Store(s.database_url)
        queued = store.create(alice["id"], INPUT, library="mini")
        r = c.post("/v1/runs", json={"input": INPUT})
        assert r.status_code == 429 and "the limit is 1" in r.text
        store.delete(queued, alice["id"])
        store.dispose()

        # 3 runs in a day (the deleted run is not counted)
        for _ in range(3):
            r = c.post("/v1/runs", json={"input": INPUT})
            assert r.status_code == 202, r.text
            wait(c, r.json()["id"])
        r = c.post("/v1/runs", json={"input": INPUT})
        assert r.status_code == 429 and "24 hours" in r.text
        assert c.get("/v1/me").json()["runs_last_day"] == 3

        # the limits are for each user: bob can still run
        login(c, "code-bob")
        assert c.post("/v1/runs", json={"input": INPUT}).status_code == 202
