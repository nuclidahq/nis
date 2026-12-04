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
    # the URL of the API as the users see it (e.g. https://nis.example.com), none: from the request
    public_url: Optional[str] = None
    # the GitHub logins that can log in (none: all GitHub users)
    allowed_users: frozenset = frozenset()
    # the limits of each user (0: no limit)
    max_active_runs: int = 4
    max_runs_per_day: int = 500
    session_days: int = 30

    @property
    def library(self) -> dict:
        """The names of the libraries in the data (library.json from docker/build_image.py)."""
        path = self.data_dir / "library.json"
        if path.is_file():
            return json.loads(path.read_text())
        return {"label": "custom", "decay": None, "reactions": None, "yields": None}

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
        public_url=os.environ.get("NIS_PUBLIC_URL") or None,
        allowed_users=frozenset(u.strip().lower() for u in os.environ.get("NIS_ALLOWED_USERS", "").split(",")
                                if u.strip()),
        max_active_runs=int(os.environ.get("NIS_MAX_ACTIVE_RUNS", "4")),
        max_runs_per_day=int(os.environ.get("NIS_MAX_RUNS_PER_DAY", "500")),
        session_days=int(os.environ.get("NIS_SESSION_DAYS", "30")),
    )
