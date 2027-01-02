"""Two intake gaps on one pulse. Adapted from the passive return experiment."""

from bz2 import compress, decompress
from collections import Counter
from dataclasses import replace
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "return_difference.py"))
R = G["S"]["R"]
FILE = HERE / "listener.json.bz2"
PLAN = "e97f0e2827a95b9c6be5e45df0e79fb5bf5102ae74862230ef866f1f89a76621"
K = 4025
INNER = (4230, 4646, 4650)


def settings():
    for n in (60, 72):
        for i in range(4):
            for arm in combinations(INNER, i):
                yield n, list(arm)


def acquire(trials_to_run=settings):
    import numpy as np

    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    assert sha256((HERE / "LISTENER_PLAN.md").read_bytes()).hexdigest() == PLAN
    sink, links, hand, _, loads, menu, _ = R["A"]["load"]()
    suffix = G["Q"]["suffix"]
    archive = []
    placement = 474962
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
                for n, arm in trials_to_run():
                    t = reserve(base, arm + [K] * n)
                    assert not clear(t, arm)
                    advance_reserved(t, {K: n}, limit=1, reverse=back)
                    if t.debit[K] == base.debit[K]:
                        advance_reserved(t, limit=1, reverse=back)
                    assert t.debit[K] == base.debit[K] + 3
                    # Include the replies following 4025's twentieth triple.
                    advance_reserved(t, limit=39, reverse=back)
                    assert t.debit[K] == base.debit[K] + 60 and not t.remaining
                    trials.append([n, arm, suffix(t, start)])
                print(placement, mute, rev, back, len(trials), flush=True)
                record = [placement, mute, rev, op.sources, pre, trials]
                if back:
                    assert archive[-1] == record
                else:
                    archive.append(record)
    return archive


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record only creates an absent archive.")
    raw = json.dumps(acquire(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    if sys.argv[1:]:
        with FILE.open("xb") as out:
            out.write(compress(raw))
    assert decompress(FILE.read_bytes()) == raw
