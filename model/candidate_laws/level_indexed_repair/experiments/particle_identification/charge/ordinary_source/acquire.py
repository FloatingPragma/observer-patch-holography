"""Follow single ordinary grants from the actual clearance of the complete opening."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402


def trial(parent, u):
    child = reserve(parent, [u])
    advance_reserved(child, [u])
    assert child.settled and child.stock[-1] == parent.stock[-1] + 1
    assert np.array_equal(parent.stock[:-1], child.stock[:-1])
    delta = child.sent - parent.sent
    assert (delta >= 0).all()
    # reserve uses the independent legal-queue forecast for stock four plus
    # the opening grant. The same complete directed odometer must result.
    assert np.array_equal(child.sent, child.expected[2])
    touched = np.flatnonzero(child.debit + child.credit != parent.debit + parent.credit)
    books = {}
    for v in touched:
        base = parent.credit[v] + parent.debit[v]
        assert parent.hand[v] == (parent.a.hand[v] + parent.debit[v]) % 3
        books[int(v)] = [
            int(parent.hand[v]),
            int(parent.debit[v]),
            int(parent.credit[v]),
            child.words(v)[base:].tobytes().hex(),
        ]
    return {"issues": int(delta.sum()), "books": books}


def main():
    meter = run_path(str(HERE / "meter.py"))
    q = meter["weights"]()
    a = prepare(5, placement=1, seed=87491, stock=4)
    assert set(q) == set(map(int, np.flatnonzero(a.active[::2])))
    bank = Settlement(a).advance()
    assert bank.settled and np.all(bank.stock[:-1] == a.active[:-1])
    unchanged = int(bank.sent.sum())
    bank.advance()
    assert int(bank.sent.sum()) == unchanged
    arms = {}
    for label, u in meter["donors"](q).items():
        arms[label] = trial(bank, u)
        print(label, u, arms[label]["issues"], "issues", flush=True)
    raw = json.dumps(
        {"opening_issues": unchanged, "blank": 0, "arms": arms},
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(archive.read_bytes())


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    main()
