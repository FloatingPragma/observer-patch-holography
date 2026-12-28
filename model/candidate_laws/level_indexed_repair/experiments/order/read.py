"""One changed priority at a time. No change to the paid service."""
from itertools import permutations
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from engine import Settlement, prepare, VERSION


def read():
    a = prepare(1)
    x = Settlement(a).advance()
    invariant = "stock hand sent credit debit mask known front direct first progress".split()
    n = pages = offers = ack = witnesses = echo = 0
    example = None
    for v in map(int, np.flatnonzero(a.active)):
        if v in (0, a.bea):
            continue
        old = [int(k) for k in a.priority[v] if k >= 0]
        for rank in permutations(old):
            if list(rank) == old:
                continue
            b = prepare(1)
            b.priority[v, :len(rank)] = rank
            y = Settlement(b).advance()
            assert all(np.array_equal(getattr(x,k), getattr(y,k)) for k in invariant)
            left, right = x.start[v:v+2]
            assert np.array_equal(x.tape[:left], y.tape[:left])
            assert np.array_equal(x.tape[right:], y.tape[right:])
            # In this calibration all working neighbours send in the first visit.
            assert x.credit[v] >= len(rank)
            for run, order in ((x, old), (y, rank)):
                initial = (e for e in run.journal(v) if e["kind"] == "credit")
                assert [next(initial)["peer"] for _ in order] == [a.address(i) for i in order]
            n += 1
            pages += int(not np.array_equal(x.page, y.page))
            offers += int(not np.array_equal(x.offer, y.offer))
            ack += int(not np.array_equal(x.ack, y.ack))
            echo += int(not np.array_equal(x.page[0], y.page[0]))
            if x.witnesses() != y.witnesses():
                witnesses += 1
                if example is None:
                    example = dict(receiver=a.address(v), before=[a.address(i) for i in old],
                                   after=[a.address(i) for i in rank], changedHistory=y.fingerprint(),
                                   lost=[w for w in x.witnesses() if w not in y.witnesses()],
                                   gained=[w for w in y.witnesses() if w not in x.witnesses()])
    return dict(law=VERSION, wholeLevel=1, stock=4, seed=1477, placement=1,
                original=x.fingerprint(), localPriorityChanges=n, comparedFields=invariant,
                unchangedOtherTapes=n, changedPageTables=pages, changedAdaPage=echo,
                changedOffers=offers, changedAckStamps=ack, changedSharedReadings=witnesses,
                firstChange=example)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    text = json.dumps(read(), indent=2) + "\n"
    if sys.argv[1:] == ["--verify"]:
        assert (HERE / "receipt.json").read_text() == text
        print("All priority comparisons matched.")
    else:
        print(text, end="")
