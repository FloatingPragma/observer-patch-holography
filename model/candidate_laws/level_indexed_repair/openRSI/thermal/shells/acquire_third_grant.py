"""Test the minimum exterior funding on low. See THIRD_GRANT.md."""

from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_aperture.py"))
ARMS = ((), (1852,), (1350,), (1350, 1852))
PROGRAMS = (
    ((1852,),),
    ((1350,),),
    ((2136,), (2136,), (3647,)),
    ((3647,), (2136, 2136)),
    ((2136, 2136, 3647),),
    ((1854, 1854), (3647,)),
    ((3647, 3647),),
)


def acquire():
    import numpy as np

    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import advance_reserved, reserve
    from engine import Settlement
    from opening import prepare

    sink, links, hand, _, loads, menu, stored = A["load"]()
    data = []
    for rev, trials in stored:
        a = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert a.sink == sink and a.bea == 5
        assert all(list(a.near[u]) == links[u] and a.hand[u] == hand[u] for u in links)
        stocks = a.stock.copy()
        stocks[sorted(loads)] = 0
        for reverse in (False, True):
            quiet = Settlement(replace(a, stock=stocks))
            quiet.advance(reverse=reverse)
            assert quiet.settled and not len(quiet.tape)
            bank = reserve(quiet, menu["low"])
            advance_reserved(bank, menu["low"], reverse=reverse)
            assert bank.settled and not bank.remaining
            w = A["words"](trials, "low", False)
            assert all(bank.words(u).tobytes() == w.get(u, b"") for u in links)
            rows = []
            for h in ARMS:
                for batches in PROGRAMS:
                    plan = (() if not h else (h,)) + batches
                    if sum(map(len, batches)) == 3:
                        plan += ((1354, 720),)
                    b = reserve(bank, Counter(u for g in plan for u in g))
                    blocks = []
                    for grants in plan:
                        cut = b.credit + b.debit
                        advance_reserved(b, grants, reverse=reverse)
                        assert b.settled
                        blocks.append(
                            [
                                [int(v), b.words(int(v))[cut[v] :].tobytes().hex()]
                                for v in np.flatnonzero(b.debit + b.credit > cut)
                            ]
                        )
                    assert not b.remaining
                    rows.append([h, blocks])
            if reverse:
                assert data[-1] == [rev, rows]
            else:
                data.append([rev, rows])
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only an absent archive.")
    raw = json.dumps(acquire(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    path = HERE / "outside_work.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
