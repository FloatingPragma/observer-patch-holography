"""Write and erase a three-valued record on the ordinary post-capture bank."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PI = HERE.parents[2]
CATCH = PI / "photon/charged_target/converted_pair"
SOURCE = run_path(str(CATCH / "opened_x.py"))
LAB = SOURCE["LAB"]
X, L, D, R, N = (SOURCE[key] for key in ("X", "L", "D", "R", "N"))
PILOTS = {L: 32670739, D: 32676891, R: 32670725}
SOURCES = {
    "flight": ("flight", X),
    "substitute": ("last", X),
    "diverted": ("flight", N),
    "dark": ("blank", X),
}


def challenge(rest, ids, k, erase):
    near = LAB["peers"](X)
    h = int(rest.hand[ids[X]])
    cycle = [near[(h + i) % 3] for i in range(3)]
    assert h == 0
    monitored = [X, *near, *PILOTS.values()]

    def snap(b):
        return {u: [int(b.debit[ids[u]]), int(b.credit[ids[u]])] for u in monitored}

    def words(b, cut):
        return {
            u: [*cut[u], b.words(ids[u])[sum(cut[u]) :].tobytes().hex()]
            for u in monitored
        }

    def grant(b, recipients):
        LAB["admit"](b, [ids[v] for v in recipients], limit=0)

    def paid_x(b, n):
        for _ in range(n):
            assert LAB["paid"](b, ids, X) is not None

    def price(b):
        sibling = LAB["reserve"](b, [ids[X], ids[X]])
        grants = 0
        while True:
            event = LAB["paid"](sibling, ids, X)
            if event is not None:
                return [grants, *event]
            assert grants < 2
            grant(sibling, [X])
            grants += 1

    write = [X] * (1 + k) + cycle[k:2]
    reset = [X] * (3 - k) + cycle[:k] if erase else []
    clocks = [
        p for p in PILOTS.values() for _ in range(3 + int(rest.stock[ids[p]] == 0))
    ]
    b = LAB["reserve"](rest, [ids[v] for v in write + reset + clocks])
    stages = {}
    start = snap(b)
    grant(b, write)
    paid_x(b, k)
    stages["write"] = words(b, start)
    cut = snap(b)
    after_write = price(b)
    if erase:
        grant(b, reset)
        paid_x(b, 3 - k)
    stages["reset"] = words(b, cut)
    cut = snap(b)
    before_read = price(b)
    # First challenge after the record is sealed. Every other payer is held.
    LAB["paid"](b, ids, X)
    for u, p in PILOTS.items():
        assert set(LAB["peers"](p)).intersection({X, *near}) == {u}
        grant(b, [p] * (3 + int(rest.stock[ids[p]] == 0)))
        for _ in range(3):
            assert LAB["paid"](b, ids, p) is not None
    assert not b.remaining
    stages["test"] = words(b, cut)
    return dict(
        stages=stages,
        write=write,
        reset=reset,
        opening=price(rest),
        after_write=after_write,
        before_read=before_read,
    )


def acquire(width):
    rows = {}
    for sense in (-1, 1):
        for origin, (case, target) in SOURCES.items():
            rest, ids = SOURCE["flight"](width, sense, case, target, assay=False)
            assert rest.stock[ids[X]] == int(origin in ("flight", "substitute"))
            assert rest.debit[ids[X]] == 0
            opening = {str(u): rest.words(ids[u]).tobytes().hex() for u in (X, D)}
            arms = {
                f"{k}/{int(e)}": challenge(rest, ids, k, e)
                for k in range(3)
                for e in (False, True)
            }
            rows[f"{sense}/{origin}"] = dict(opening=opening, arms=arms)
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    original = acquire(3)
    assert original == acquire(4)
    raw = json.dumps(original, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("48 write/read comparisons reproduced on both Level 202 collars.")
