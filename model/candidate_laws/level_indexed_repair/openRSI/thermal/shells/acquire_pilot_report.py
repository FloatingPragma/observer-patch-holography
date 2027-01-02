"""Obtain the station books in PILOT_REPORT_PLAN.md with the ordinary native service."""

from collections import Counter
from dataclasses import replace
from bz2 import compress, decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "return_difference.py"))
Q, S = G["Q"], G["S"]
R = S["R"]
FILE = HERE / "pilot_report.json.bz2"
PLAN = "ce0dbf0d6f88fa8c4215513e61f5c45df3df41470a4b0795bc9e84780c358c52"
K, P = 6295, 6046
TAIL = [3271, 3454, 3643, 3836, 4035, 4238, 4447, 4660, 4879, 5102, 5331, 5564, 5803, P]
ROUTE = {
    3251: [
        3251,
        3432,
        3249,
        3428,
        3245,
        3424,
        3241,
        3422,
        3243,
        3426,
        3247,
        3430,
        3255,
        3438,
        3259,
        3442,
        3267,
        3450,
    ]
    + TAIL,
    3070: [
        3070,
        2897,
        3066,
        2893,
        3062,
        2891,
        3064,
        2895,
        3068,
        2903,
        3076,
        2907,
        3080,
        2915,
        3088,
        2919,
        3092,
    ]
    + TAIL,
}
ROUTE[2897] = ROUTE[3070][1:]
FIRST = {3251: 18, 3070: 17, 2897: 15}
PANEL = (4230, 3633, None, 1350, 1852)


def settings(h):
    # Zero identifies the two controls, with and without the single pulse.
    yield 216, 0, 0, False
    yield 216, 0, 1, False
    for n, late in (
        [(216, False), (180, False), (216, True)]
        if h in (4230, 3633, 1350)
        else [(216, False)]
    ):
        for x in (3070, 2897, 3251):
            for j in range(3):
                yield n, x, FIRST[x] + j, late


def exposure(source, back, n, x, credit, late):
    from continuation import reserve, advance_reserved

    path = ROUTE[x] if x else []
    launch = [K] * n + ([2893] if credit else [])
    t = reserve(source, launch + path[:-1] * 3)
    start = source.credit + source.debit
    advance_reserved(t, launch, limit=0, reverse=back)
    pending = {u: v for v, u in pairwise(path[:-1])}
    if x:
        pending[x] = None
    cuts = []
    while pending:
        assert not t.settled
        advance_reserved(t, limit=1, reverse=back)
        for u, v in list(pending.items()):
            if start[u] == t.credit[u] + t.debit[u]:
                continue
            local = t.words(u)[start[u] :].tobytes()
            if u == x:
                ready = t.credit[u] >= credit and (not late or local[-1] % 8 < 3)
            else:
                ready = any(
                    w & 8 and w % 8 >= 3 and t.priority[u, w % 8 - 3] == v
                    for w in local
                )
            if ready:
                advance_reserved(t, [u] * 3, limit=0, reverse=back)
                assert t.funding_log[u, int(start[u]) + len(local)] == (3,)
                cuts.append([u, len(local)])
                del pending[u]
    advance_reserved(t, reverse=back)
    assert t.settled and not t.remaining
    return cuts, Q["suffix"](t, start)


def acquire(panel=PANEL, menu_for=settings, run=exposure):
    import numpy as np

    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    assert sha256((HERE / "PILOT_REPORT_PLAN.md").read_bytes()).hexdigest() == PLAN
    sink, links, hand, _, loads, menu, _ = R["A"]["load"]()
    labelled = G["data"](Q["FILE"], G["P"]["DIGEST"])
    records = []
    for rev in (False, True):
        flag, muted, _, low, pre, series = labelled[2 * int(rev)]
        assert flag == rev and not muted
        op = prepare(202, 496677, stock=1, seed=1477, reverse_priority=rev)
        assert (
            op.sink == sink
            and op.bea == 5
            and all(
                list(op.near[u]) == links[u] and op.hand[u] == hand[u] for u in links
            )
        )
        stock = op.stock.copy()
        stock[sorted(loads)] = 0
        for back in (False, True):

            def clear(t, g, expected):
                start = t.credit + t.debit
                advance_reserved(t, g, reverse=back)
                assert t.settled and Q["suffix"](t, start) == expected

            parent = Settlement(replace(op, stock=stock)).advance(reverse=back)
            assert parent.settled and not np.any(parent.credit)
            b = reserve(parent, menu["low"])
            clear(b, menu["low"], low)
            base = reserve(b, Counter(u for group in R["common"]() for u in group))
            for g, expected in zip(R["common"](), pre, strict=True):
                clear(base, g, expected)
            rows = []
            for h in panel:
                source = base
                if h is not None:
                    source = reserve(base, [h])
                    clear(source, [h], next(step for k, step, _ in series if k == h))
                for setting in menu_for(h):
                    cuts, posts = run(source, back, *setting)
                    rows.append([h, *setting, cuts, posts])
                print(rev, back, h, len(rows), flush=True)
            if back:
                assert records[-1] == [rev, rows]
            else:
                records.append([rev, rows])
    return records


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record only creates an absent archive.")
    raw = json.dumps(acquire(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    if sys.argv[1:]:
        with FILE.open("xb") as out:
            out.write(compress(raw))
    assert decompress(FILE.read_bytes()) == raw
