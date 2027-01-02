"""Two first-arrival orders at fixed cost. See TWO_ORDERS_NATIVE_PLAN.md."""

from bz2 import compress, decompress
from collections import Counter
from dataclasses import replace
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "return_difference.py"))
R = G["S"]["R"]
FILE = HERE / "two_orders.json.bz2"
PLAN = "1ba899386dd36fe3d6ab05f4ac4b740a11f54433fe216b0c3ba42bf183be386d"
K = 4025
NEAR = {4230, 4646, 4650, 4232, 4640, 4652, 4236, 3838, 4654}
PROBES = (3834, 5546, 4429, 4437)


FIXED = (4232, 5546, 4650, 4433, 4652)
SECOND = "00f42a6e6f39645ab0e7772496a3677d8648d2cccf3bb790e01c531484aba9f1"


def settings(vacant, fixed=False):
    far = sorted(vacant - NEAR)
    assert len(far) == 50
    for u, (n, load) in product(
        (4230 if fixed else 4650, 4646), [(90, False), (108, False), (90, True)]
    ):
        yield n, ([u, 4650] if fixed else [u]) + (far if load else [])


def collect(t, base, n, back, probes):
    from continuation import advance_reserved

    fields = {u: [] for u in probes}
    assert all(base.debit[u] == 0 for u in probes[:2])
    advance_reserved(t, {K: n}, limit=0, reverse=back)
    # The first side can be empty. Retain through the intake after triple 30.
    last_intake = False
    while not last_intake:
        last_intake = t.debit[K] == base.debit[K] + 90
        assert not t.settled
        size = t.credit + t.debit
        outgoing = {
            v: list(map(int, [v, t.mask[v], *t.known[v], *t.page[v]]))
            for u in probes
            for v in t.a.near[u]
        }
        advance_reserved(t, limit=1, reverse=back)
        for u in probes:
            for q in t.words(u)[size[u] :]:
                if q % 8 >= 3:
                    v = int(t.a.priority[u, q % 8 - 3])
                    fields[u].append(outgoing[v])
    assert t.debit[K] == base.debit[K] + 90 and not t.remaining
    return [fields[u] for u in probes]


def acquire(fixed=False):
    import numpy as np

    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    assert sha256((HERE / "TWO_ORDERS_NATIVE_PLAN.md").read_bytes()).hexdigest() == PLAN
    sink, links, hand, _, loads, menu, _ = R["A"]["load"]()
    suffix = G["Q"]["suffix"]
    archive = []
    if fixed:
        assert (
            sha256((HERE / "FIXED_SUPPLIERS_PLAN.md").read_bytes()).hexdigest()
            == SECOND
        )
    placement = 533557 if fixed else 571332
    for mute in (False, True):
        for rev in (False, True):
            op = prepare(
                202,
                placement,
                stock=1,
                seed=1477,
                reverse_priority=rev,
                mute_fifth=mute,
            )
            assert op.sink == sink and all(
                list(op.near[u]) == row and op.hand[u] == hand[u]
                for u, row in links.items()
            )
            stock = op.stock.copy()
            stock[sorted(loads)] = 0
            for back in (False, True):
                parent = Settlement(replace(op, stock=stock)).advance(reverse=back)
                assert parent.settled and not np.any(parent.credit)

                def clear(t, g):
                    start = t.credit + t.debit
                    advance_reserved(t, g, reverse=back)
                    assert t.settled
                    return suffix(t, start)

                low = reserve(parent, menu["low"])
                pre = [clear(low, menu["low"])]
                base = reserve(
                    low, Counter(u for group in R["common"]() for u in group)
                )
                pre.extend(clear(base, g) for g in R["common"]())
                start = base.credit + base.debit
                vacant = {u for u in links if not base.stock[u]}
                assert len(vacant) == 59 and not base.remaining
                trials = []
                for n, arm in settings(vacant, fixed):
                    t = reserve(base, arm + [K] * n)
                    assert not clear(t, arm)
                    fields = collect(t, base, n, back, FIXED if fixed else PROBES)
                    trials.append([n, arm, suffix(t, start), fields])
                print(placement, mute, rev, back, len(trials), flush=True)
                record = [placement, mute, rev, op.sources, pre, trials]
                if back:
                    assert archive[-1] == record
                else:
                    archive.append(record)
    return archive


if __name__ == "__main__":
    fixed = "--fixed" in sys.argv[1:]
    if fixed:
        sys.argv.remove("--fixed")
        FILE = HERE / "fixed_suppliers.json.bz2"
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record only creates an absent archive.")
    raw = json.dumps(acquire(fixed), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    if sys.argv[1:]:
        with FILE.open("xb") as out:
            out.write(compress(raw))
    assert decompress(FILE.read_bytes()) == raw
