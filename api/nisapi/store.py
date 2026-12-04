"""The database: users, their tokens and their runs (SQLAlchemy: SQLite for one machine, or PostgreSQL with
NIS_DATABASE_URL).

The API process and the worker processes use it. The workers set a run to running, then to done or failed.
Each run has an owner, and the API gives a user only their own runs.
"""

import hashlib
import uuid
from datetime import datetime, timedelta, timezone
from typing import Optional

import sqlalchemy as sa
from sqlalchemy.engine import Engine

metadata = sa.MetaData()

users = sa.Table(
    "users", metadata,
    sa.Column("id", sa.Integer, primary_key=True, autoincrement=True),
    sa.Column("github_id", sa.BigInteger, nullable=False, unique=True),
    sa.Column("login", sa.String(100), nullable=False),
    sa.Column("name", sa.String(200), nullable=True),
    sa.Column("avatar_url", sa.String(500), nullable=True),
    sa.Column("created_at", sa.DateTime(timezone=True), nullable=False),
    sa.Column("last_login_at", sa.DateTime(timezone=True), nullable=True),
)

# the sessions (from the GitHub login) and the API keys of the users. Only the SHA-256 of a token is kept.
tokens = sa.Table(
    "tokens", metadata,
    sa.Column("id", sa.String(32), primary_key=True),
    sa.Column("user_id", sa.Integer, sa.ForeignKey("users.id", ondelete="CASCADE"), nullable=False, index=True),
    sa.Column("kind", sa.String(16), nullable=False),  # session or key
    sa.Column("name", sa.String(200), nullable=True),
    sa.Column("token_hash", sa.String(64), nullable=False, unique=True),
    sa.Column("created_at", sa.DateTime(timezone=True), nullable=False),
    sa.Column("expires_at", sa.DateTime(timezone=True), nullable=True),
    sa.Column("last_used_at", sa.DateTime(timezone=True), nullable=True),
)

runs = sa.Table(
    "runs", metadata,
    sa.Column("id", sa.String(32), primary_key=True),
    sa.Column("owner_id", sa.Integer, sa.ForeignKey("users.id", ondelete="CASCADE"), nullable=False, index=True),
    sa.Column("name", sa.String(200), nullable=True),
    sa.Column("library", sa.String(200), nullable=False),
    sa.Column("status", sa.String(16), nullable=False, index=True),
    sa.Column("created_at", sa.DateTime(timezone=True), nullable=False, index=True),
    sa.Column("started_at", sa.DateTime(timezone=True), nullable=True),
    sa.Column("finished_at", sa.DateTime(timezone=True), nullable=True),
    sa.Column("input", sa.JSON, nullable=False),
    sa.Column("result", sa.JSON, nullable=True),
    sa.Column("error", sa.Text, nullable=True),
)

SUMMARY = [runs.c.id, runs.c.name, runs.c.library, runs.c.status, runs.c.created_at,
           runs.c.started_at, runs.c.finished_at, runs.c.error]
TOKEN_FIELDS = [tokens.c.id, tokens.c.kind, tokens.c.name, tokens.c.created_at, tokens.c.expires_at,
                tokens.c.last_used_at]
ACTIVE = ("queued", "running")


def now() -> datetime:
    return datetime.now(timezone.utc)


def token_hash(token: str) -> str:
    return hashlib.sha256(token.encode()).hexdigest()


def _utc(row) -> Optional[dict]:
    """A row as a dict. SQLite gives the times with no time zone: they are UTC."""
    if row is None:
        return None
    row = dict(row)
    for key, value in row.items():
        if isinstance(value, datetime) and value.tzinfo is None:
            row[key] = value.replace(tzinfo=timezone.utc)
    return row


class Store:
    def __init__(self, url: str):
        self.engine: Engine = self._engine(url)
        metadata.create_all(self.engine)

    @staticmethod
    def _engine(url: str) -> Engine:
        if url.startswith("sqlite"):
            engine = sa.create_engine(url, connect_args={"check_same_thread": False, "timeout": 30})

            @sa.event.listens_for(engine, "connect")
            def _pragmas(dbapi_connection, _record):
                cursor = dbapi_connection.cursor()
                # WAL: the API can read while a worker writes
                cursor.execute("PRAGMA journal_mode=WAL")
                cursor.execute("PRAGMA busy_timeout=30000")
                # delete the runs and the tokens of a user with the user
                cursor.execute("PRAGMA foreign_keys=ON")
                cursor.close()
            return engine
        return sa.create_engine(url, pool_pre_ping=True)

    def dispose(self):
        self.engine.dispose()

    # ---- users and tokens ----

    def github_user(self, github_id: int, login: str, name: Optional[str], avatar_url: Optional[str]) -> dict:
        """Make or update the user of a GitHub account (the login and the name can change, the id does not)."""
        values = {"login": login, "name": name, "avatar_url": avatar_url, "last_login_at": now()}
        with self.engine.begin() as conn:
            user_id = conn.execute(sa.select(users.c.id).where(users.c.github_id == github_id)).scalar()
            if user_id is None:
                user_id = conn.execute(users.insert().values(github_id=github_id, created_at=now(), **values)
                                       ).inserted_primary_key[0]
            else:
                conn.execute(users.update().where(users.c.id == user_id).values(**values))
            return _utc(conn.execute(sa.select(users).where(users.c.id == user_id)).mappings().first())

    def add_token(self, user_id: int, token: str, kind: str, name: Optional[str] = None,
                  lifetime: Optional[timedelta] = None) -> dict:
        token_id = uuid.uuid4().hex
        with self.engine.begin() as conn:
            conn.execute(tokens.insert().values(id=token_id, user_id=user_id, kind=kind, name=name,
                                                token_hash=token_hash(token), created_at=now(),
                                                expires_at=now() + lifetime if lifetime else None))
            return _utc(conn.execute(sa.select(*TOKEN_FIELDS).where(tokens.c.id == token_id)).mappings().first())

    def user_for_token(self, token: str) -> Optional[dict]:
        """The user of a token, or None if the token is not known or expired."""
        with self.engine.connect() as conn:
            row = _utc(conn.execute(
                sa.select(users, tokens.c.id.label("token_id"), tokens.c.expires_at, tokens.c.last_used_at)
                .join(tokens, tokens.c.user_id == users.c.id)
                .where(tokens.c.token_hash == token_hash(token))).mappings().first())
        if row is None or (row["expires_at"] is not None and row["expires_at"] <= now()):
            return None
        # the time of the last use, not more than one write each minute
        if row["last_used_at"] is None or now() - row["last_used_at"] > timedelta(minutes=1):
            with self.engine.begin() as conn:
                conn.execute(tokens.update().where(tokens.c.id == row["token_id"]).values(last_used_at=now()))
        return row

    def delete_token(self, token: str):
        with self.engine.begin() as conn:
            conn.execute(tokens.delete().where(tokens.c.token_hash == token_hash(token)))

    def keys(self, user_id: int) -> list[dict]:
        with self.engine.connect() as conn:
            rows = conn.execute(sa.select(*TOKEN_FIELDS).where(tokens.c.user_id == user_id, tokens.c.kind == "key")
                                .order_by(tokens.c.created_at.desc())).mappings().all()
        return [_utc(r) for r in rows]

    def delete_key(self, user_id: int, key_id: str) -> bool:
        with self.engine.begin() as conn:
            return conn.execute(tokens.delete().where(tokens.c.id == key_id, tokens.c.user_id == user_id,
                                                      tokens.c.kind == "key")).rowcount > 0

    # ---- runs (the API: always for one user) ----

    def create(self, owner_id: int, input: dict, library: str, name: Optional[str] = None) -> str:
        run_id = uuid.uuid4().hex
        with self.engine.begin() as conn:
            conn.execute(runs.insert().values(id=run_id, owner_id=owner_id, name=name, library=library,
                                              status="queued", created_at=now(), input=input))
        return run_id

    def get(self, run_id: str, owner_id: Optional[int] = None) -> Optional[dict]:
        """A run, if owner_id is its owner (owner_id None: any owner, only for the queue)."""
        where = [runs.c.id == run_id] + ([runs.c.owner_id == owner_id] if owner_id is not None else [])
        with self.engine.connect() as conn:
            return _utc(conn.execute(sa.select(runs).where(*where)).mappings().first())

    def list(self, owner_id: int, limit: int, offset: int, status: Optional[str] = None) -> tuple[list[dict], int]:
        where = [runs.c.owner_id == owner_id] + ([runs.c.status == status] if status else [])
        with self.engine.connect() as conn:
            rows = conn.execute(sa.select(*SUMMARY).where(*where).order_by(runs.c.created_at.desc(), runs.c.id)
                                .limit(limit).offset(offset)).mappings().all()
            total = conn.execute(sa.select(sa.func.count()).select_from(runs).where(*where)).scalar_one()
        return [_utc(r) for r in rows], total

    def delete(self, run_id: str, owner_id: int) -> bool:
        with self.engine.begin() as conn:
            return conn.execute(runs.delete().where(runs.c.id == run_id, runs.c.owner_id == owner_id)).rowcount > 0

    def counts(self, owner_id: int) -> tuple[int, int]:
        """The active (queued or running) runs of a user, and the runs of the user in the last 24 hours."""
        with self.engine.connect() as conn:
            active = conn.execute(sa.select(sa.func.count()).select_from(runs).where(
                runs.c.owner_id == owner_id, runs.c.status.in_(ACTIVE))).scalar_one()
            day = conn.execute(sa.select(sa.func.count()).select_from(runs).where(
                runs.c.owner_id == owner_id, runs.c.created_at >= now() - timedelta(days=1))).scalar_one()
        return active, day

    # ---- the queue and the workers ----

    def unfinished(self) -> list[str]:
        """The queued and running runs, the oldest first: after a restart they are run again."""
        with self.engine.connect() as conn:
            return list(conn.execute(sa.select(runs.c.id).where(runs.c.status.in_(ACTIVE))
                                     .order_by(runs.c.created_at, runs.c.id)).scalars())

    def requeue(self, run_id: str):
        with self.engine.begin() as conn:
            conn.execute(runs.update().where(runs.c.id == run_id)
                         .values(status="queued", started_at=None, finished_at=None, result=None, error=None))

    def start(self, run_id: str) -> Optional[dict]:
        """Set a queued run to running, and give its input. None if it is not queued (e.g. deleted)."""
        with self.engine.begin() as conn:
            changed = conn.execute(runs.update().where(runs.c.id == run_id, runs.c.status == "queued")
                                   .values(status="running", started_at=now())).rowcount
            if not changed:
                return None
            return conn.execute(sa.select(runs.c.input).where(runs.c.id == run_id)).scalar_one()

    def finish(self, run_id: str, result: Optional[dict] = None, error: Optional[str] = None):
        """Set a run to done (with a result) or failed (with an error), if it is not finished yet."""
        with self.engine.begin() as conn:
            conn.execute(runs.update().where(runs.c.id == run_id, runs.c.status.in_(ACTIVE))
                         .values(status="failed" if error else "done", finished_at=now(), result=result,
                                 error=error))
