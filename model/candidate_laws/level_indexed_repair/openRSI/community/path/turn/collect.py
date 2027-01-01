"""Acquire the funded turns in the native reference service."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
ARMS = HERE.parents[3] / (
    "experiments/particle_identification/joint/field_probe_x/reversible_command/"
    "continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms"
)
decide = run_path(str(HERE / "control.py"))["decide"]
load = run_path(str(ARMS / "check.py"))["load"]


def preparations(lab):
    for name, row in lab["rows"].items():
        if name.endswith("0000"):
            stock = row["stock"]
            yield name[:-4], stock
            if name.startswith("Z-"):
                yield (
                    "swap" + name[:-4],
                    stock[:2] + stock[4:6] + stock[2:4] + stock[6:],
                )


def slots(a, ids, role):
    priority = a.priority[ids[role]].tolist()
    return tuple(
        3 + priority.index(ids[j]) for j in (1 - role, 2 + 4 * role, 4 + 4 * role)
    )


def release(A, a, ids, reverse, enrolled, turns):
    bank = A["Settlement"](a)
    actions = []
    saved = [None, None]
    for turn in range(turns):
        for final, length in enumerate((64, 32)):
            bank.advance(limit=2 * length, reverse=reverse)
            dose = []
            for i, u in enumerate(ids[:2]):
                doors = slots(a, ids, i)
                book = bank.words(u).tolist()
                assert book.count(doors[0]) == 96 * turn + (96 if final else 64)
                amount, saved[i] = decide(
                    i,
                    doors,
                    book,
                    bank.front[i, : bank.credit[u]],
                    turn,
                    final,
                    saved[i],
                    enrolled,
                )
                dose.extend(amount)
            actions.append(dose)
            if any(dose):
                command = dict(zip(ids[2:], dose, strict=True))
                bank = A["reserve"](bank, command)
                A["advance_reserved"](bank, command, limit=0)
    bank.advance(reverse=reverse)
    assert bank.settled and not bank.remaining
    return dict(
        actions=actions + [[0] * 8] * (8 - len(actions)),
        words=[bank.words(u).tobytes().hex() for u in ids],
        front=[bank.front[i, : bank.credit[u]].tolist() for i, u in enumerate(ids[:2])],
    )


def acquire(enrolled):
    A = run_path(str(ARMS / "acquire.py"))
    for lab in load("poles"):
        level, side = lab["level"], lab["side"]
        for rev in (False, True):
            a, ids = A["setup"](level, side, rev, False)
            assert ids == lab["ids"]
            rows = {}
            for name, stock in preparations(lab):
                counts = a.stock.copy()
                counts[ids] = stock
                app = replace(a, stock=counts)
                turns = 1 if enrolled and name.startswith("swap") else 4
                row = release(A, app, ids, False, enrolled, turns)
                assert row == release(A, app, ids, True, enrolled, turns)
                rows[name] = row
            print(level, side, rev, len(rows), flush=True)
            yield dict(level=level, side=side, priority_reversed=rev, rows=rows)


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--enrolled", "--record"}:
        raise SystemExit("Enable assertions. Use --record only for a new acquisition.")
    enrolled = "--enrolled" in sys.argv
    data = json.dumps(
        list(acquire(enrolled)), sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / ("enrolled.json.gz" if enrolled else "books.json.gz")
    if "--record" in sys.argv:
        with path.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert data == decompress(path.read_bytes())
    print(sha256(data).hexdigest())
