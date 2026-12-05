"""The settings of the API, from environment variables (the Docker image sets the data paths)."""

import json
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Optional


def _file(env: str, default: Path) -> Optional[Path]:
    """The path of env, or default. None if the file does not exist (an optional data file)."""
    path = Path(os.environ.get(env, default))
    return path if path.is_file() else None


@dataclass(frozen=True)
class Settings:
    data_dir: Path
    decay_data: Optional[Path]
    reaction_data: Optional[Path]
    fission_yields: Optional[Path]
    sf_yields: Optional[Path]
    database_url: str
    workers: int
    # the GitHub OAuth app of the login (https://github.com/settings/developers), callback <public_url>/auth/github/callback
    github_client_id: str = ""
    github_client_secret: str = ""
    # the URL of the API as the users see it (e.g. https://nis.example.com): needed for the GitHub login
    public_url: Optional[str] = None
    # the GitHub logins or GitHub user ids (numbers) that can always use the server (e.g. the administrator).
    # An id is better: a login can change, and another person can then take the old login.
    allowed_users: frozenset = frozenset()
    # True: only the users in allowed_users and the invited users (python -m nisapi.admin invite) can log in.
    # False with no allowed_users: all GitHub users can log in.
    invite_only: bool = True
    # the limits of each user (0: no limit). The month is the calendar month in UTC.
    max_active_runs: int = 4
    max_runs_per_day: int = 100
    max_runs_per_month: int = 1000
    max_stored_runs: int = 1000
    max_keys: int = 50
    session_days: int = 30
    # the longest time of one run in s: a longer run is stopped (0: no limit)
    run_timeout: float = 600.0
    # the most nuclide values in the result of a run (all the steps): 250000 is about 6 MB of JSON
    max_result_values: int = 250_000

    @property
    def library(self) -> dict:
        """The names of the libraries in the data (library.json from docker/build_image.py)."""
        path = self.data_dir / "library.json"
        if path.is_file():
            return json.loads(path.read_text())
        return {"label": "custom", "decay": None, "reactions": None, "yields": None}

    @property
    def login_configured(self) -> bool:
        return bool(self.github_client_id and self.github_client_secret)

    @property
    def open(self) -> bool:
        """All GitHub users can use the server (no invites)."""
        return not self.invite_only and not self.allowed_users

    def allowed(self, github_id: int, login: str) -> bool:
        """If the GitHub user is in allowed_users (the invites in the database are not in this check)."""
        return str(github_id) in self.allowed_users or login.lower() in self.allowed_users

    @property
    def label(self) -> str:
        return self.library.get("label", "custom")


def load() -> Settings:
    data_dir = Path(os.environ.get("NIS_DATA_DIR", "/opt/nis/data"))
    return Settings(
        data_dir=data_dir,
        decay_data=_file("NIS_DECAY_DATA", data_dir / "decay.dec"),
        reaction_data=_file("NIS_REACTION_DATA", data_dir / "reactions.nisreac"),
        fission_yields=_file("NIS_FISSION_YIELDS", data_dir / "yields.nfy"),
        sf_yields=_file("NIS_SPONTANEOUS_YIELDS", data_dir / "yields.sfy"),
        database_url=os.environ.get("NIS_DATABASE_URL", "sqlite:///nis-runs.db"),
        workers=max(1, int(os.environ.get("NIS_WORKERS", "1"))),
        github_client_id=os.environ.get("NIS_GITHUB_CLIENT_ID", ""),
        github_client_secret=os.environ.get("NIS_GITHUB_CLIENT_SECRET", ""),
        public_url=(os.environ.get("NIS_PUBLIC_URL") or "").rstrip("/") or None,
        allowed_users=frozenset(u.strip().lower() for u in os.environ.get("NIS_ALLOWED_USERS", "").split(",")
                                if u.strip()),
        invite_only=os.environ.get("NIS_INVITE_ONLY", "true").strip().lower() not in ("0", "false", "no", "off"),
        max_active_runs=int(os.environ.get("NIS_MAX_ACTIVE_RUNS", "4")),
        max_runs_per_day=int(os.environ.get("NIS_MAX_RUNS_PER_DAY", "100")),
        max_runs_per_month=int(os.environ.get("NIS_MAX_RUNS_PER_MONTH", "1000")),
        max_stored_runs=int(os.environ.get("NIS_MAX_STORED_RUNS", "1000")),
        max_keys=int(os.environ.get("NIS_MAX_KEYS", "50")),
        session_days=int(os.environ.get("NIS_SESSION_DAYS", "30")),
        run_timeout=float(os.environ.get("NIS_RUN_TIMEOUT", "600")),
        max_result_values=int(os.environ.get("NIS_MAX_RESULT_VALUES", "250000")),
    )
