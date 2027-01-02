"""One prepaid emitter and two passive markers. See TWIN_RETURN_PLAN.md."""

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
A = run_path(str(HERE / "acquire_pilot_report.py"))
FILE = HERE / "twin_return.json.bz2"
PLAN = "f3c5d7b574a7058526d82cf0b2a90243d413770a8f8e49d4599f9097540ee0ec"
K = 4025
INNER = (4230, 4646, 4650)
SIX = tuple(sorted((*INNER, 4232, 4640, 4652)))


def subsets(group):
    for n in range(1 + len(group)):
        yield from combinations(group, n)


def settings(placement, mute, vacant):
    if placement == 474962 and not mute:
        for arm in subsets(SIX):
            yield 48, list(arm)
        for arm in subsets(INNER):
            yield 48, sorted((vacant - set(SIX)) | set(arm))
            yield 60, list(arm)
    else:
        for arm in subsets(INNER):
            yield 48, list(arm)


def acquire():
    import numpy as np

    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    assert sha256((HERE / "TWIN_RETURN_PLAN.md").read_bytes()).hexdigest() == PLAN
    sink, links, hand, _, loads, menu, _ = A["R"]["A"]["load"]()
    suffix = A["Q"]["suffix"]
    archive = []
    for placement in (474962, 315):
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
                        low, Counter(u for group in A["R"]["common"]() for u in group)
                    )
                    pre.extend(clear(base, g) for g in A["R"]["common"]())
                    start = base.credit + base.debit
                    vacant = {u for u in links if not base.stock[u]}
                    assert len(vacant) == 59 and not base.remaining
                    trials = []
                    for n, arm in settings(placement, mute, vacant):
                        t = reserve(base, arm + [K] * n)
                        assert not clear(t, arm)
                        advance_reserved(t, {K: n}, limit=1, reverse=back)
                        if t.debit[K] == base.debit[K]:
                            advance_reserved(t, limit=1, reverse=back)
                        assert t.debit[K] == base.debit[K] + 3
                        # Include the replies following 4025's sixteenth triple.
                        advance_reserved(t, limit=31, reverse=back)
                        assert t.debit[K] == base.debit[K] + 48 and not t.remaining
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
