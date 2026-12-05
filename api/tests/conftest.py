"""The test helpers: the settings with the small data, a fake GitHub for the login, and a logged in client."""

import dataclasses
import time
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import httpx
import pytest
from fastapi.testclient import TestClient

from nisapi import auth
from nisapi.app import create_app
from nisapi.config import Settings

MINI = Path(__file__).resolve().parents[2] / "src" / "tests" / "resources" / "mini"

# 1 hour of irradiation of Al27 and Co59. The values are from the nis program with the same input and data.
INPUT = {
    "nuclides": {"Al27": 1e24, "Co59": 1e24},
    "steps": [{"dt": 3600}],
    "spectrum": {"energies": [0, 10, 20], "values": [5e15, 1e15]},
}
EXPECTED = {"Al28": 2.46719e16, "Co59": 9.99923e23, "Co60": 7.69015e19, "Ni60": 5.76834e14, "Si28": 4.33194e17}
EXPECTED_ACTIVITY = 1.27505e14
EXPECTED_HEAT = 61.6821

# the users of the fake GitHub, by the code that GitHub gives to the callback
GITHUB_USERS = {
    "code-alice": {"id": 1001, "login": "alice", "name": "Alice", "avatar_url": "https://example.com/a.png"},
    "code-bob": {"id": 1002, "login": "bob", "name": None, "avatar_url": None},
}


def settings(tmp_path, reaction_data=True, **changes) -> Settings:
    s = Settings(data_dir=MINI, decay_data=MINI / "decay.dec",
                 reaction_data=MINI / "reactions.reac" if reaction_data else None,
                 fission_yields=None, sf_yields=None,
                 database_url=f"sqlite:///{tmp_path / 'runs.db'}", workers=1,
                 github_client_id="client-id", github_client_secret="client-secret",
                 public_url="http://testserver", invite_only=False)
    return dataclasses.replace(s, **changes)


def fake_github() -> httpx.MockTransport:
    """GitHub: a code gives an access token, the access token gives the user."""
    def handler(request: httpx.Request) -> httpx.Response:
        url = str(request.url)
        if url == auth.GITHUB_TOKEN:
            form = parse_qs(request.content.decode())
            assert form["client_id"] == ["client-id"] and form["client_secret"] == ["client-secret"]
            code = form["code"][0]
            if code not in GITHUB_USERS:
                return httpx.Response(200, json={"error": "bad_verification_code"})
            return httpx.Response(200, json={"access_token": "gho-" + code, "token_type": "bearer"})
        if url == auth.GITHUB_USER:
            code = request.headers["authorization"].removeprefix("Bearer gho-")
            if code not in GITHUB_USERS:
                return httpx.Response(401, json={"message": "Bad credentials"})
            return httpx.Response(200, json=GITHUB_USERS[code])
        return httpx.Response(404)
    return httpx.MockTransport(handler)


def start_login(client, next=None) -> str:
    """Go to /auth/github/login: the state that GitHub gives back."""
    r = client.get("/auth/github/login", params={"next": next} if next else None, follow_redirects=False)
    assert r.status_code == 302, r.text
    location = urlparse(r.headers["location"])
    assert f"{location.scheme}://{location.netloc}{location.path}" == auth.GITHUB_AUTHORIZE
    query = parse_qs(location.query)
    assert query["client_id"] == ["client-id"]
    assert query["redirect_uri"] == ["http://testserver/auth/github/callback"]
    return query["state"][0]


def login(client, code="code-alice", next=None) -> str:
    """Log in with the fake GitHub. The client has the session cookie, and the answer is the session token."""
    state = start_login(client, next)
    r = client.get("/auth/github/callback", params={"code": code, "state": state}, follow_redirects=False)
    assert r.status_code == 302, r.text
    return client.cookies[auth.SESSION_COOKIE]


def bearer(token: str) -> dict:
    return {"Authorization": f"Bearer {token}"}


@pytest.fixture
def client(tmp_path):
    """A client that is logged in as alice."""
    with TestClient(create_app(settings(tmp_path), fake_github())) as c:
        login(c)
        yield c


def wait(client, run_id, timeout=120, headers=None):
    """The run when it is finished."""
    end = time.monotonic() + timeout
    while time.monotonic() < end:
        run = client.get(f"/v1/runs/{run_id}", headers=headers).json()
        if run["status"] in ("done", "failed"):
            return run
        time.sleep(0.1)
    raise TimeoutError(f"run {run_id} is not finished after {timeout} s")


def check_expected(step):
    for name, atoms in EXPECTED.items():
        assert step["nuclides"][name] == pytest.approx(atoms, rel=1e-5), name
    assert step["activity"] == pytest.approx(EXPECTED_ACTIVITY, rel=1e-5)
    assert step["decay_heat"]["total"] == pytest.approx(EXPECTED_HEAT, rel=1e-5)
