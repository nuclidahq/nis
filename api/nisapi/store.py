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

# the invited GitHub users (python -m nisapi.admin invite). An invite by login gets the GitHub id at the first
# login: after that only the id is checked (a login can change, and another person can then take it).
invites = sa.Table(
    "invites", metadata,
    sa.Column("id", sa.Integer, primary_key=True, autoincrement=True),
    sa.Column("login", sa.String(100), nullable=True, index=True),  # lowercase
    sa.Column("github_id", sa.BigInteger, nullable=True, unique=True),
    sa.Column("note", sa.String(200), nullable=True),
    sa.Column("created_at", sa.DateTime(timezone=True), nullable=False),
    sa.Column("used_at", sa.DateTime(timezone=True), nullable=True),
)

# one row for each new run, for the limits of runs in a day and in a month: a deleted run is still counted
run_log = sa.Table(
    "run_log", metadata,
    sa.Column("id", sa.Integer, primary_key=True, autoincrement=True),
    sa.Column("user_id", sa.Integer, sa.ForeignKey("users.id", ondelete="CASCADE"), nullable=False, index=True),
    sa.Column("created_at", sa.DateTime(timezone=True), nullable=False, index=True),
)

SUMMARY = [runs.c.id, runs.c.name, runs.c.library, runs.c.status, runs.c.created_at,
           runs.c.started_at, runs.c.finished_at, runs.c.error]
TOKEN_FIELDS = [tokens.c.id, tokens.c.kind, tokens.c.name, tokens.c.created_at, tokens.c.expires_at,
                tokens.c.last_used_at]
ACTIVE = ("queued", "running")


def now() -> datetime:
    return datetime.now(timezone.utc)


def month_start(t: Optional[datetime] = None) -> datetime:
    """The start of the calendar month (UTC) of t."""
    t = t or now()
    return t.replace(day=1, hour=0, minute=0, second=0, microsecond=0)


def next_month_start(t: Optional[datetime] = None) -> datetime:
    start = month_start(t)
    return start.replace(year=start.year + 1, month=1) if start.month == 12 else start.replace(month=start.month + 1)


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
                  lifetime: Optional[timedelta] = None, keep_sessions: int = 20) -> dict:
        """Add a token. For a session, the expired sessions of the user and the oldest ones over keep_sessions go."""
        token_id = uuid.uuid4().hex
        with self.engine.begin() as conn:
            conn.execute(tokens.insert().values(id=token_id, user_id=user_id, kind=kind, name=name,
                                                token_hash=token_hash(token), created_at=now(),
                                                expires_at=now() + lifetime if lifetime else None))
            if kind == "session":
                conn.execute(tokens.delete().where(tokens.c.user_id == user_id, tokens.c.expires_at <= now()))
                old = list(conn.execute(sa.select(tokens.c.id).where(tokens.c.user_id == user_id,
                                                                     tokens.c.kind == "session")
                                        .order_by(tokens.c.created_at.desc()).offset(keep_sessions)).scalars())
                if old:
                    conn.execute(tokens.delete().where(tokens.c.id.in_(old)))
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

    def count_keys(self, user_id: int) -> int:
        with self.engine.connect() as conn:
            return conn.execute(sa.select(sa.func.count()).select_from(tokens).where(
                tokens.c.user_id == user_id, tokens.c.kind == "key")).scalar_one()

    def delete_key(self, user_id: int, key_id: str) -> bool:
        with self.engine.begin() as conn:
            return conn.execute(tokens.delete().where(tokens.c.id == key_id, tokens.c.user_id == user_id,
                                                      tokens.c.kind == "key")).rowcount > 0

    # ---- invites ----

    def invite(self, login: Optional[str] = None, github_id: Optional[int] = None,
               note: Optional[str] = None) -> dict:
        """Invite a GitHub user by login or by id. An invite that is already there is given back."""
        if (login is None) == (github_id is None):
            raise ValueError("give a login or a GitHub id")
        login = login.strip().lower() if login else None
        with self.engine.begin() as conn:
            if github_id is not None:
                where = invites.c.github_id == github_id
            else:
                # the invite of this login, or the invite of the user that has this login now
                user_id = conn.execute(sa.select(users.c.github_id).where(sa.func.lower(users.c.login) == login)
                                       ).scalar()
                where = (sa.and_(invites.c.login == login, invites.c.github_id.is_(None)) if user_id is None
                         else invites.c.github_id == user_id)
                github_id = user_id
            row = conn.execute(sa.select(invites).where(where)).mappings().first()
            if row is None:
                invite_id = conn.execute(invites.insert().values(login=login, github_id=github_id, note=note,
                                                                 created_at=now())).inserted_primary_key[0]
                row = conn.execute(sa.select(invites).where(invites.c.id == invite_id)).mappings().first()
            return _utc(row)

    def invited(self, github_id: int, login: str) -> bool:
        """If the GitHub user has an invite (by id, or by login if the invite is not used yet)."""
        with self.engine.connect() as conn:
            return conn.execute(sa.select(invites.c.id).where(sa.or_(
                invites.c.github_id == github_id,
                sa.and_(invites.c.github_id.is_(None), invites.c.login == login.lower()))).limit(1)
            ).first() is not None

    def use_invite(self, github_id: int, login: str):
        """At the login: an invite by login gets the GitHub id of the user."""
        unused = sa.and_(invites.c.github_id.is_(None), invites.c.login == login.lower())
        with self.engine.begin() as conn:
            if conn.execute(sa.select(invites.c.id).where(invites.c.github_id == github_id)).first() is None:
                first = conn.execute(sa.select(sa.func.min(invites.c.id)).where(unused)).scalar()
                if first is not None:
                    conn.execute(invites.update().where(invites.c.id == first)
                                 .values(github_id=github_id, used_at=now()))
            # the other invites of the login are not needed (the id is unique)
            conn.execute(invites.delete().where(unused))
            conn.execute(invites.update().where(invites.c.github_id == github_id, invites.c.used_at.is_(None))
                         .values(used_at=now()))

    def invites(self) -> list[dict]:
        with self.engine.connect() as conn:
            rows = conn.execute(sa.select(invites, users.c.login.label("user_login"))
                                .join(users, users.c.github_id == invites.c.github_id, isouter=True)
                                .order_by(invites.c.created_at)).mappings().all()
        return [_utc(r) for r in rows]

    def revoke(self, login: Optional[str] = None, github_id: Optional[int] = None) -> int:
        """Delete the invite of a GitHub user (by login or id), and the sessions and keys of the user.
        The runs stay (delete_user deletes them). The number of deleted invites."""
        login = login.strip().lower() if login else None
        with self.engine.begin() as conn:
            if github_id is None and login is not None:
                github_id = conn.execute(sa.select(users.c.github_id).where(sa.func.lower(users.c.login) == login)
                                         ).scalar()
            where = [invites.c.github_id == github_id] if github_id is not None else []
            if login is not None:
                where.append(sa.and_(invites.c.github_id.is_(None), invites.c.login == login))
            count = conn.execute(invites.delete().where(sa.or_(*where))).rowcount if where else 0
            if github_id is not None:
                user_id = conn.execute(sa.select(users.c.id).where(users.c.github_id == github_id)).scalar()
                if user_id is not None:
                    conn.execute(tokens.delete().where(tokens.c.user_id == user_id))
            return count

    def users(self) -> list[dict]:
        """All the users, with their runs this month and their stored runs."""
        month = (sa.select(sa.func.count()).select_from(run_log)
                 .where(run_log.c.user_id == users.c.id, run_log.c.created_at >= month_start())
                 .scalar_subquery())
        stored = sa.select(sa.func.count()).select_from(runs).where(runs.c.owner_id == users.c.id).scalar_subquery()
        with self.engine.connect() as conn:
            rows = conn.execute(sa.select(users, month.label("runs_this_month"), stored.label("stored_runs"))
                                .order_by(users.c.created_at)).mappings().all()
        return [_utc(r) for r in rows]

    def delete_user(self, login: str) -> bool:
        """Delete a user, with the runs, the sessions and the keys of the user (the invite stays)."""
        with self.engine.begin() as conn:
            user_id = conn.execute(sa.select(users.c.id).where(sa.func.lower(users.c.login) == login.lower())
                                   ).scalar()
            if user_id is None:
                return False
            for table, column in ((runs, runs.c.owner_id), (tokens, tokens.c.user_id), (run_log, run_log.c.user_id)):
                conn.execute(table.delete().where(column == user_id))
            conn.execute(users.delete().where(users.c.id == user_id))
            return True

    # ---- runs (the API: always for one user) ----

    def create(self, owner_id: int, input: dict, library: str, name: Optional[str] = None) -> str:
        run_id = uuid.uuid4().hex
        with self.engine.begin() as conn:
            conn.execute(runs.insert().values(id=run_id, owner_id=owner_id, name=name, library=library,
                                              status="queued", created_at=now(), input=input))
            conn.execute(run_log.insert().values(user_id=owner_id, created_at=now()))
            # the log is only for this month and the last 24 hours
            conn.execute(run_log.delete().where(run_log.c.user_id == owner_id,
                                                run_log.c.created_at < month_start() - timedelta(days=2)))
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

    def counts(self, owner_id: int) -> tuple[int, int, int, int]:
        """The active (queued or running) runs of a user, the new runs of the user in the last 24 hours and in this
        month (also the deleted ones), and all the stored runs of the user."""
        with self.engine.connect() as conn:
            active = conn.execute(sa.select(sa.func.count()).select_from(runs).where(
                runs.c.owner_id == owner_id, runs.c.status.in_(ACTIVE))).scalar_one()
            day = conn.execute(sa.select(sa.func.count()).select_from(run_log).where(
                run_log.c.user_id == owner_id, run_log.c.created_at >= now() - timedelta(days=1))).scalar_one()
            month = conn.execute(sa.select(sa.func.count()).select_from(run_log).where(
                run_log.c.user_id == owner_id, run_log.c.created_at >= month_start())).scalar_one()
            stored = conn.execute(sa.select(sa.func.count()).select_from(runs).where(
                runs.c.owner_id == owner_id)).scalar_one()
        return active, day, month, stored

    # ---- the queue and the workers ----

    def queued(self) -> list[str]:
        """The queued runs, the oldest first: after a restart they go in the queue again."""
        with self.engine.connect() as conn:
            return list(conn.execute(sa.select(runs.c.id).where(runs.c.status == "queued")
                                     .order_by(runs.c.created_at, runs.c.id)).scalars())

    def fail_running(self, error: str) -> int:
        """After a restart: the runs that were running fail (they are not run again: a run that stopped the server
        would stop it again at each start)."""
        with self.engine.begin() as conn:
            return conn.execute(runs.update().where(runs.c.status == "running")
                                .values(status="failed", finished_at=now(), error=error)).rowcount

    def requeue(self, run_id: str):
        """A running run goes back in the queue (its worker stopped because of another run)."""
        with self.engine.begin() as conn:
            conn.execute(runs.update().where(runs.c.id == run_id, runs.c.status == "running")
                         .values(status="queued", started_at=None))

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
