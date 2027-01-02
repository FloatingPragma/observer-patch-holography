"""Extend the existing 108-unit launch to 36 pilot triples. See THREE_STAMPS_PLAN.md."""

from bz2 import compress, decompress
from collections import Counter
from dataclasses import replace
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_two_orders.py"))
K = A["K"]
FILE = HERE / "three_stamps.json.bz2"
PLAN = "a97110842002888cc3b8968486ff7ab84468aabef2e6b44c17b3ca684daadcbf"


def acquire():
    import numpy as np

    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import advance_reserved, reserve
    from opening import prepare
    from engine import Settlement

    assert sha256((HERE / "THREE_STAMPS_PLAN.md").read_bytes()).hexdigest() == PLAN
    sink, links, hand, _, loads, menu, _ = A["R"]["A"]["load"]()
    suffix = A["G"]["Q"]["suffix"]
    common = A["R"]["common"]()
    out = []
    for mute in (False, True):
        for rev in (False, True):
            op = prepare(
                202, 571332, stock=1, seed=1477, reverse_priority=rev, mute_fifth=mute
            )
            assert op.sink == sink and all(
                list(op.near[u]) == vs and op.hand[u] == hand[u]
                for u, vs in links.items()
            )
            stock = op.stock.copy()
            stock[sorted(loads)] = 0
            for back in (False, True):
                parent = Settlement(replace(op, stock=stock)).advance(reverse=back)
                assert parent.settled and not np.any(parent.credit)

                def clear(t, g):
                    before = t.credit + t.debit
                    advance_reserved(t, g, reverse=back)
                    assert t.settled
                    return suffix(t, before)

                low = reserve(parent, menu["low"])
                pre = [clear(low, menu["low"])]
                base = reserve(low, Counter(u for group in common for u in group))
                pre.extend(clear(base, g) for g in common)
                start = base.credit + base.debit
                trials = []
                for arm in (4650, 4646):
                    t = reserve(base, [arm] + [K] * 108)
                    assert not clear(t, [arm])
                    advance_reserved(t, {K: 108}, limit=0, reverse=back)
                    finish = False
                    while not finish:
                        finish = t.debit[K] == base.debit[K] + 108
                        assert not t.settled
                        advance_reserved(t, limit=1, reverse=back)
                    assert t.debit[K] == base.debit[K] + 108 and not t.remaining
                    trials.append([108, [arm], suffix(t, start)])
                row = [571332, mute, rev, op.sources, pre, trials]
                if not back:
                    out.append(row)
                else:
                    assert row == out[-1]
    return out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = json.dumps(acquire(), separators=(",", ":")).encode()
    if "--record" in sys.argv[1:]:
        with FILE.open("xb") as fd:
            fd.write(compress(raw))
    assert raw == decompress(FILE.read_bytes())
    print(sha256(raw).hexdigest())
