"""Price actual incident and backward deposits independently on the weighed optical X."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PREV = run_path(str(HERE.parent / "impulse/acquire.py"))
G, LAB, X, R, L, D = (PREV[k] for k in ("G", "LAB", "X", "R", "L", "D"))
PORTS = (X, R, L, D)
SIDE_FIRST, SIDE_SECOND = tuple(v for v in LAB["peers"](R) if v != X)
W = (X, R, L, D, SIDE_FIRST, SIDE_SECOND)


def fund(bank, ids, grants):
    units = [ids[u] for u in grants]
    child = LAB["reserve"](bank, units)
    LAB["admit"](child, units, limit=0)
    return child


def meter(bank, ids, u):
    """Spend down this site, then bid its next task and record the first rescue."""
    cp = LAB["reserve"](bank, [ids[u], ids[u]])
    tasks = []
    for _ in range(8):
        job = PREV["pay"](cp, ids, u)
        tasks.append(job)
        if not job:
            break
    assert tasks[-1] is None
    rescue = []
    for _ in range(2):
        LAB["admit"](cp, [ids[u]], limit=0)
        rescue.append(PREV["pay"](cp, ids, u))
        if rescue[-1]:
            break
    assert rescue[-1]
    return [tasks, rescue]


def acquire(width):
    rows, free, charts = {}, {}, {}
    for sense in (-1, 1):
        ids, starts = G["prepare"](width, sense, R)
        for kind, orig in starts.items():
            enroll = orig
            charts.update(
                {
                    str(u): [
                        list(LAB["peers"](u)),
                        [
                            2 * orig.a.names[int(v) // 2] + int(v) % 2
                            for v in orig.priority[ids[u]]
                            if v >= 0
                        ],
                    ]
                    for u in W
                }
            )
            initial = {str(u): orig.words(ids[u]).tobytes().hex() for u in W}
            for mode in ("off", "one", "two", "separate", "substitute"):
                bank = fund(orig, ids, [])
                events = []
                stages = []

                def stage():
                    stages.append({str(u): meter(bank, ids, u) for u in W})

                def issue(u):
                    z = PREV["pay"](bank, ids, u)
                    events.append(z)
                    return z

                stage()
                grants = []

                def give(items):
                    nonlocal bank
                    bank = fund(bank, ids, items)
                    grants.append([len(events), items])

                if mode != "off":
                    give([R] * 4 if mode == "two" else [R])
                    assert issue(R)[1] == X
                    if mode == "separate":
                        stage()
                        issue(X)
                    if mode in ("two", "separate"):
                        if mode == "separate":
                            give([R] * 3)
                        for v in (SIDE_FIRST, SIDE_SECOND, X):
                            assert issue(R)[1] == v
                    if mode == "substitute":
                        give([SIDE_FIRST, SIDE_SECOND, X])
                stage()
                for _ in range(3):
                    z = issue(X)
                    stage()
                    if z is None:
                        break
                assert z is None
                terminal = {str(u): bank.words(ids[u]).tobytes().hex() for u in W}
                # Independently buy the next target payment, leaving the three feeders held.
                reply = fund(bank, ids, [X])
                release = PREV["pay"](reply, ids, X)
                # With/without the funded target challenge, compare all fresh paid words
                # across high, separated and substitute. Remote routes may reach the collar.
                future = {}
                for name, cp in (("off", fund(bank, ids, [])), ("on", reply)):
                    before = cp.credit + cp.debit
                    cp.advance()
                    assert cp.settled
                    future[name] = {
                        str(2 * cp.a.names[j // 2] + j % 2): cp.words(j)[
                            int(before[j]) :
                        ]
                        .tobytes()
                        .hex()
                        for j in np.flatnonzero(cp.credit + cp.debit != before)
                    }
                key = f"{sense}/{kind}/{mode}"
                rows[key] = dict(
                    start=initial,
                    funds=grants,
                    steps=events,
                    stages=stages,
                    terminal=terminal,
                    release=release,
                )
                free[key] = future
                if mode == "two":
                    enroll = bank
                    high = future
                if mode in ("separate", "substitute"):
                    assert np.array_equal(bank.stock, enroll.stock) and np.array_equal(
                        bank.hand, enroll.hand
                    )
                    assert bank.progress[0] % 2 == enroll.progress[0] % 2
                    assert future == high
    return rows, charts, free


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    a, charts, first = acquire(3)
    b, other, second = acquire(4)
    assert charts == other and a == b
    raw = json.dumps(
        dict(rows=a, charts=charts, free={"3": first, "4": second}),
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "30 separately metered optical, direct and vacant two-dose comparisons reproduced on both collars."
    )
