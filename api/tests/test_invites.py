"""Tests of the invites, the limit of runs in a month, and the admin command."""

from datetime import datetime, timedelta, timezone

import pytest
from fastapi.testclient import TestClient

from conftest import INPUT, bearer, fake_github, login, settings, start_login
from nisapi import admin
from nisapi.app import create_app
from nisapi.store import Store, month_start, next_month_start, run_log


def callback(client, code):
    state = start_login(client)
    return client.get("/auth/github/callback", params={"code": code, "state": state}, follow_redirects=False)


def test_invite_only(tmp_path):
    s = settings(tmp_path, invite_only=True, allowed_users=frozenset({"alice"}))
    with TestClient(create_app(s, fake_github())) as c:
        # alice is in the allow list, bob has no invite
        login(c, "code-alice")
        r = callback(c, "code-bob")
        assert r.status_code == 403 and "no invite" in r.text

        # an invite by login: at the login, the invite gets the GitHub id of bob
        store = Store(s.database_url)
        store.invite(login="Bob", note="Bob B.")
        bob = login(c, "code-bob")
        key = c.post("/v1/keys", json={"name": "k"}).json()["token"]
        [invite] = store.invites()
        assert (invite["login"], invite["github_id"], invite["user_login"]) == ("bob", 1002, "bob")
        assert invite["used_at"] is not None
        assert store.invite(login="bob")["id"] == invite["id"]  # the same invite

        # bob changes his login: the invite is for the id
        assert store.invited(1002, "bobby") and not store.invited(9999, "bob")

        # revoke: the session and the key of bob do not work any more
        assert store.revoke(login="bob") == 1
        for token in (bob, key):
            assert c.get("/v1/me", headers=bearer(token)).status_code == 401
        assert callback(c, "code-bob").status_code == 403

        # an invite by id
        store.invite(github_id=1002)
        login(c, "code-bob")
        assert c.get("/v1/me").json()["login"] == "bob"
        assert store.revoke(github_id=1002) == 1
        assert c.get("/v1/me").status_code == 401
        store.dispose()


def test_open_server(tmp_path):
    """No invites and no allow list: all GitHub users."""
    with TestClient(create_app(settings(tmp_path, invite_only=False), fake_github())) as c:
        login(c, "code-bob")
        assert c.get("/v1/me").json()["login"] == "bob"


def test_month_limit(tmp_path):
    s = settings(tmp_path, max_runs_per_month=2, max_runs_per_day=0)
    with TestClient(create_app(s, fake_github())) as c:
        login(c)
        c.app.state.runner.submit = lambda run_id: None
        me = c.get("/v1/me").json()
        store = Store(s.database_url)
        # a run of the last month is not counted
        with store.engine.begin() as conn:
            conn.execute(run_log.insert().values(user_id=me["id"],
                                                 created_at=month_start() - timedelta(minutes=1)))
        for _ in range(2):
            run_id = c.post("/v1/runs", json={"input": INPUT}).json()["id"]
            assert c.delete(f"/v1/runs/{run_id}").status_code == 204
        r = c.post("/v1/runs", json={"input": INPUT})
        assert r.status_code == 429 and "this month" in r.text
        assert 0 < int(r.headers["retry-after"]) <= 31 * 86400
        me = c.get("/v1/me").json()
        assert (me["max_runs_per_month"], me["runs_this_month"]) == (2, 2)
        assert datetime.fromisoformat(me["month_ends_at"]) == next_month_start()
        store.dispose()


def test_months():
    t = datetime(2026, 12, 31, 23, 59, tzinfo=timezone.utc)
    assert month_start(t) == datetime(2026, 12, 1, tzinfo=timezone.utc)
    assert next_month_start(t) == datetime(2027, 1, 1, tzinfo=timezone.utc)
    assert next_month_start(datetime(2026, 2, 10, tzinfo=timezone.utc)) == datetime(2026, 3, 1, tzinfo=timezone.utc)


def test_admin(tmp_path, monkeypatch, capsys):
    s = settings(tmp_path, invite_only=True)
    monkeypatch.setenv("NIS_DATABASE_URL", s.database_url)
    admin.main(["invite", "alice", "--note", "me"])
    admin.main(["invite", "--id", "1002"])
    with TestClient(create_app(s, fake_github())) as c:
        login(c, "code-alice")
        login(c, "code-bob")
        c.app.state.runner.submit = lambda run_id: None
        assert c.post("/v1/runs", json={"input": INPUT}).status_code == 202
    admin.main(["invites"])
    admin.main(["users"])
    out = capsys.readouterr().out
    assert "invited: alice" in out and "invited: id 1002" in out
    assert "alice" in out and "1001" in out and "me" in out

    # backups: only the newest 2 stay
    folder = tmp_path / "backups"
    copies = []
    for i in range(3):
        monkeypatch.setattr(admin, "datetime", type("T", (), {"now": staticmethod(
            lambda tz=None, i=i: datetime(2026, 1, 1, 0, 0, i, tzinfo=timezone.utc))}))
        copies.append(admin.backup(s.database_url, folder, keep=2))
    assert sorted(folder.iterdir()) == copies[1:]
    assert [u["login"] for u in Store(f"sqlite:///{copies[-1]}").users()] == ["alice", "bob"]

    admin.main(["delete-user", "bob", "--yes"])
    admin.main(["revoke", "alice"])
    store = Store(s.database_url)
    assert [u["login"] for u in store.users()] == ["alice"] and len(store.invites()) == 1
    store.dispose()
    with pytest.raises(SystemExit):
        admin.main(["invite"])
