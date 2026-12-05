"""The administration of the server, on the command line (in the container: docker compose exec nis ...).

    python -m nisapi.admin invite alice             invite a GitHub user by login
    python -m nisapi.admin invite --id 12345678     invite a GitHub user by id (https://api.github.com/users/<login>)
    python -m nisapi.admin revoke alice             delete the invite, the sessions and the API keys of a user
    python -m nisapi.admin invites                  the invites
    python -m nisapi.admin users                    the users, with their runs this month
    python -m nisapi.admin delete-user alice        delete a user with all their runs (the invite stays)
    python -m nisapi.admin backup /var/lib/nis/backups --keep 14
                                                    a copy of the SQLite database (also while the server runs)

The database is NIS_DATABASE_URL, as for the server.
"""

import argparse
import os
import sqlite3
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Optional

from sqlalchemy.engine import make_url

from .store import Store

BACKUP_PREFIX = "runs-"


def _url() -> str:
    return os.environ.get("NIS_DATABASE_URL", "sqlite:///nis-runs.db")


def _time(t: Optional[datetime]) -> str:
    return t.strftime("%Y-%m-%d %H:%M") if t else "-"


def _table(rows: list[list], header: list[str]):
    rows = [header] + [[str(v) for v in row] for row in rows]
    widths = [max(len(row[i]) for row in rows) for i in range(len(header))]
    for row in rows:
        print("  ".join(v.ljust(w) for v, w in zip(row, widths)).rstrip())


def backup(url: str, folder: Path, keep: int) -> Path:
    """Copy the SQLite database to folder/runs-<time>.db with the SQLite backup API (a correct copy also while the
    server writes). Then only the newest keep copies stay (0: all)."""
    database = make_url(url)
    if database.get_backend_name() != "sqlite" or not database.database:
        raise SystemExit("error: backup is only for SQLite (for PostgreSQL, use pg_dump)")
    source = Path(database.database)
    if not source.is_file():
        raise SystemExit(f"error: no database at {source}")
    folder.mkdir(parents=True, exist_ok=True)
    target = folder / f"{BACKUP_PREFIX}{datetime.now(timezone.utc):%Y%m%d-%H%M%S}.db"
    partial = target.with_suffix(".partial")
    src, dst = sqlite3.connect(source, timeout=30), sqlite3.connect(partial)
    try:
        src.backup(dst)
    finally:
        dst.close()
        src.close()
    partial.replace(target)
    if keep > 0:
        for old in sorted(folder.glob(f"{BACKUP_PREFIX}*.db"))[:-keep]:
            old.unlink()
    return target


def main(argv: Optional[list[str]] = None):
    parser = argparse.ArgumentParser(prog="python -m nisapi.admin", description=__doc__.split("\n")[0])
    commands = parser.add_subparsers(dest="command", required=True)

    p = commands.add_parser("invite", help="invite a GitHub user")
    p.add_argument("login", nargs="?", help="the GitHub login")
    p.add_argument("--id", type=int, dest="github_id", help="the GitHub user id (better: a login can change)")
    p.add_argument("--note", help="a note, e.g. the name of the person")

    p = commands.add_parser("revoke", help="delete the invite, the sessions and the API keys of a user")
    p.add_argument("login", nargs="?")
    p.add_argument("--id", type=int, dest="github_id")

    commands.add_parser("invites", help="the invites")
    commands.add_parser("users", help="the users")

    p = commands.add_parser("delete-user", help="delete a user with all their runs")
    p.add_argument("login")
    p.add_argument("--yes", action="store_true", help="do not ask")

    p = commands.add_parser("backup", help="a copy of the SQLite database")
    p.add_argument("folder", type=Path)
    p.add_argument("--keep", type=int, default=14, help="the number of copies to keep (0: all)")

    args = parser.parse_args(argv)

    if args.command == "backup":
        print(backup(_url(), args.folder, args.keep))
        return

    store = Store(_url())
    try:
        if args.command in ("invite", "revoke") and (args.login is None) == (args.github_id is None):
            parser.error(f"{args.command}: give a login or --id")
        if args.command == "invite":
            invite = store.invite(login=args.login, github_id=args.github_id, note=args.note)
            who = f"id {invite['github_id']}" if invite["github_id"] else invite["login"]
            print(f"invited: {who}")
        elif args.command == "revoke":
            count = store.revoke(login=args.login, github_id=args.github_id)
            print(f"deleted {count} invite(s); the sessions and API keys of the user are deleted")
        elif args.command == "invites":
            _table([[i["id"], i["login"] or "-", i["github_id"] or "-", i["user_login"] or "-", _time(i["created_at"]),
                     _time(i["used_at"]), i["note"] or ""] for i in store.invites()],
                   ["id", "invited login", "github id", "user now", "created", "first login", "note"])
        elif args.command == "users":
            _table([[u["login"], u["github_id"], u["name"] or "", _time(u["created_at"]), _time(u["last_login_at"]),
                     u["runs_this_month"], u["stored_runs"]] for u in store.users()],
                   ["login", "github id", "name", "created", "last login", "runs this month", "stored runs"])
        elif args.command == "delete-user":
            if not args.yes and input(f"delete {args.login} and all their runs? [y/N] ").strip().lower() != "y":
                sys.exit("not deleted")
            print("deleted" if store.delete_user(args.login) else f"no user {args.login}")
    finally:
        store.dispose()


if __name__ == "__main__":
    main()
