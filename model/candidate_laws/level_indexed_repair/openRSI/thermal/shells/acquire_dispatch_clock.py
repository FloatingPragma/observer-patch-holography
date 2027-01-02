"""Repeat the signed listener experiment after a balanced permutation of grants."""

from bz2 import compress, decompress
from collections import Counter
from dataclasses import replace
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_listener.py"))
PLAN = "6eb86b850987498811c9f01bc903f718eb0afb475eeae218719517b5a84982e6"
FILE = HERE / "dispatch_clock.json.bz2"
K = A["K"]


def reorder(menu):
    units = Counter(menu["low"])
    for batch in A["R"]["common"]():
        units.update(batch)
    assert units.total() == 206
    return sorted(units.elements(), reverse=True)


PAIRS = ((4025, 4437), (4437, 4025), (4021, 4228), (4228, 4021))
LOCAL = HERE / "local_order.json.bz2"


def acquire(local=False):
    import numpy as np

    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    assert sha256((HERE / "DISPATCH_PLAN.md").read_bytes()).hexdigest() == PLAN
    sink, links, hand, _, loads, menu, _ = A["R"]["A"]["load"]()
    suffix = A["G"]["Q"]["suffix"]
    units = reorder(menu)
    archive = []
    for rev in (False, True):
        op = prepare(202, 474962, stock=1, seed=1477, reverse_priority=rev)
        assert op.sink == sink and all(
            list(op.near[u]) == row and op.hand[u] == hand[u]
            for u, row in links.items()
        )
        stock = op.stock.copy()
        stock[sorted(loads)] = 0
        for back in (False, True):
            parent = Settlement(replace(op, stock=stock)).advance(reverse=back)
            assert parent.settled and not np.any(parent.credit)
            base = reserve(parent, Counter(units))
            pre = []
            purchases = (
                [menu["low"], *A["R"]["common"]()] if local else [{u: 1} for u in units]
            )
            for grant in purchases:
                old = base.credit + base.debit
                advance_reserved(base, grant, reverse=back)
                assert base.settled
                pre.append(suffix(base, old))
            assert not base.remaining and sum(not base.stock[u] for u in links) == 59
            start = base.credit + base.debit
            trials = []
            cases = [(60, list(pair)) for pair in PAIRS] if local else A["settings"]()
            for n, arm in cases:
                if n != 60:
                    continue
                t = reserve(base, arm + [K] * n)
                prior = []
                if local:
                    for v in arm:
                        pos = t.credit + t.debit
                        advance_reserved(t, {v: 1}, reverse=back)
                        assert t.settled
                        prior.append(suffix(t, pos))
                else:
                    advance_reserved(t, arm, reverse=back)
                    assert t.settled and not suffix(t, start)
                cut = t.credit + t.debit
                first = int(t.debit[K])
                advance_reserved(t, {K: n}, limit=1, reverse=back)
                if t.debit[K] == first:
                    advance_reserved(t, limit=1, reverse=back)
                assert t.debit[K] == first + 3
                advance_reserved(t, limit=39, reverse=back)
                assert t.debit[K] == first + 60 and not t.remaining
                trials.append([n, arm, suffix(t, cut)] + ([prior] if local else []))
            record = [474962, False, rev, op.sources, pre, trials]
            print(rev, back, len(pre), len(trials), flush=True)
            if back:
                assert archive[-1] == record
            else:
                archive.append(record)
    return archive


if __name__ == "__main__":
    local = "--local" in sys.argv[1:]
    path = LOCAL if local else FILE
    args = [a for a in sys.argv[1:] if a != "--local"]
    if not __debug__ or args not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record only creates an absent archive.")
    raw = json.dumps(acquire(local), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    if args:
        with path.open("xb") as out:
            out.write(compress(raw))
    assert decompress(path.read_bytes()) == raw
