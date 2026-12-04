"""Tests of the runs, with the small data of the integration tests (src/tests/resources/mini), no downloads.
The client is logged in (conftest.py, with a fake GitHub).

    uv sync --group api
    uv run --group api pytest api/tests
"""

import time

import pytest
from fastapi.testclient import TestClient

from nisapi.app import create_app
from nisapi.store import Store

from conftest import INPUT, check_expected, fake_github, login, settings, wait


def test_library(client):
    lib = client.get("/v1/library").json()
    assert lib["has_reaction_data"] and not lib["has_fission_yields"]
    assert client.get("/health").json()["status"] == "ok"


def test_run(client):
    """The same result as the nis program."""
    r = client.post("/v1/runs", json={"name": "Al and Co", "input": INPUT})
    assert r.status_code == 202, r.text
    assert r.json()["status"] in ("queued", "running", "done")
    assert r.headers["location"] == f"/v1/runs/{r.json()['id']}"
    run = wait(client, r.json()["id"])
    assert run["status"] == "done", run["error"]
    assert run["name"] == "Al and Co"
    [step] = run["result"]["steps"]
    assert step["time"] == 3600 and step["flux"] == pytest.approx(6e15 * 1e4)
    check_expected(step)
    # the nuclides under the threshold (1e10 atoms) are not in the result
    assert all(v >= 1e10 for v in step["nuclides"].values())


def test_steps(client):
    """Irradiation then cooling: the times add up, the flux of each step, and Al28 (2.2 min) decays in the cooling."""
    body = {"input": {**INPUT, "steps": [{"dt": 3600, "flux": 6e19}, {"dt": 3600, "flux": 0}], "threshold": 0}}
    run = wait(client, client.post("/v1/runs", json=body).json()["id"])
    assert run["status"] == "done", run["error"]
    first, second = run["result"]["steps"]
    assert (first["time"], second["time"]) == (3600, 7200)
    assert (first["flux"], second["flux"]) == (6e19, 0)
    check_expected(first)  # 6e19 n/m^2/s is the total of the spectrum (6e15 n/cm^2/s)
    assert second["nuclides"]["Al28"] < 1e-6 * first["nuclides"]["Al28"]
    assert second["nuclides"]["Co59"] == pytest.approx(first["nuclides"]["Co59"], rel=1e-9)


def test_names_are_canonical(client):
    body = {"input": {**INPUT, "nuclides": {"al27": 1e24, "CO59": 1e24}}}
    r = client.post("/v1/runs", json=body)
    assert r.status_code == 202
    assert r.json()["input"]["nuclides"] == {"Al27": 1e24, "Co59": 1e24}


@pytest.mark.parametrize("body, message", [
    ({"input": {**INPUT, "nuclides": {"Xx99": 1}}}, "unknown nuclides: Xx99"),
    ({"input": {**INPUT, "nuclides": {"Co-60": 1}}}, "unknown nuclides: Co-60"),
    ({"input": {**INPUT, "nuclides": {"Co60": 1, "co60": 2}}}, "two times"),
    ({}, "Field required"),
    ({"input": INPUT, "deck": "dt 10"}, "Extra inputs are not permitted"),
    ({"input": {**INPUT, "steps": []}}, "at least 1"),
    ({"input": {**INPUT, "steps": [{"dt": -1}]}}, "greater than 0"),
    ({"input": {**INPUT, "spectrum": {"energies": [0, 10], "values": [1, 2]}}}, "one more value"),
    ({"input": {**INPUT, "spectrum": {"energies": [10, 0, 20], "values": [1, 2]}}}, "ascending"),
    ({"input": {"nuclides": {"Co59": 1}, "steps": [{"dt": 1, "flux": 1e10}]}}, "needs a spectrum"),
])
def test_bad_input(client, body, message):
    r = client.post("/v1/runs", json=body)
    assert r.status_code == 422
    assert message in r.text


def test_decay_only_library(tmp_path):
    """A library with no reaction data: decay only runs, and a run with a spectrum is an error."""
    with TestClient(create_app(settings(tmp_path, reaction_data=False), fake_github())) as client:
        login(client)
        assert not client.get("/v1/library").json()["has_reaction_data"]
        r = client.post("/v1/runs", json={"input": INPUT})
        assert r.status_code == 422 and "no reaction data" in r.text
        run = wait(client, client.post("/v1/runs", json={"input": {"nuclides": {"Co60": 1e20},
                                                                            "steps": [{"dt": 1e9}]}}).json()["id"])
        assert run["status"] == "done", run["error"]
        # Co60: half-life 5.27 y, so 1e9 s is about 6 half-lives
        nuclides = run["result"]["steps"][0]["nuclides"]
        assert 0.01 < nuclides["Co60"] / 1e20 < 0.02 and nuclides["Ni60"] > 0.98e20


def test_list_get_delete(client):
    ids = [client.post("/v1/runs", json={"name": f"run {i}", "input": INPUT}).json()["id"] for i in range(3)]
    for run_id in ids:
        wait(client, run_id)
    runs = client.get("/v1/runs", params={"limit": 2}).json()
    assert runs["total"] == 3 and runs["limit"] == 2
    assert [r["id"] for r in runs["runs"]] == ids[::-1][:2]  # the newest first
    assert "result" not in runs["runs"][0]
    assert client.get("/v1/runs", params={"status": "failed"}).json()["total"] == 0

    assert client.delete(f"/v1/runs/{ids[0]}").status_code == 204
    assert client.get(f"/v1/runs/{ids[0]}").status_code == 404
    assert client.delete(f"/v1/runs/{ids[0]}").status_code == 404
    assert client.get("/v1/runs").json()["total"] == 2


def test_worker_killed(client):
    """If a worker process stops (e.g. the system stops it for memory), the API makes a new pool of workers."""
    import os
    import signal
    run = wait(client, client.post("/v1/runs", json={"input": INPUT}).json()["id"])
    assert run["status"] == "done"
    pool = client.app.state.runner._pool
    for pid in list(pool._processes):
        os.kill(pid, signal.SIGKILL)
    time.sleep(0.5)
    for _ in range(2):
        r = client.post("/v1/runs", json={"input": INPUT})
        assert r.status_code == 202, r.text
        run = wait(client, r.json()["id"])
        assert run["status"] == "done", run["error"]
        check_expected(run["result"]["steps"][0])
    assert client.app.state.runner._pool is not pool


def test_queued_runs_after_restart(tmp_path):
    """A run that is queued (or running) when the API stops is run when it starts again."""
    s = settings(tmp_path)
    store = Store(s.database_url)
    alice = store.github_user(1001, "alice", None, None)  # the alice of the fake GitHub
    queued = store.create(alice["id"], INPUT, library="mini")
    running = store.create(alice["id"], INPUT, library="mini")
    store.start(running)  # as if the API stopped in the run
    store.dispose()
    with TestClient(create_app(s, fake_github())) as client:
        login(client, "code-alice")
        for run_id in (queued, running):
            run = wait(client, run_id)
            assert run["status"] == "done", run["error"]
            check_expected(run["result"]["steps"][0])
