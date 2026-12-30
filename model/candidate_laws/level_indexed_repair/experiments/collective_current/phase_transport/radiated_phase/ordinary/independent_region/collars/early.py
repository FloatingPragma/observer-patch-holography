"""Check whether the apparently equivalent releases mechanically rejoin near the source."""

from copy import deepcopy
from pathlib import Path
from runpy import run_path
import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
SRC, CORE = 196243, 196252


def test(width, first, second):
    a, ids, dist = LAB["opening"](width)
    banks = []
    for label in (first, second):
        b = LAB["BASE"]["SETTLE"](a)
        for u, v in LAB["PROGRAMS"][label]:
            ticket = LAB["BASE"]["PAY"](b, ids[u])
            assert list(map(int, ticket[:2])) == [u, v]
        banks.append(b)
    for n in range(1, 41):
        for b in banks:
            b.advance(limit=1)
            assert not b.mask.any() and not b.page.any()
        x, y = banks
        assert np.array_equal(x.progress, y.progress)
        changed = np.flatnonzero((x.stock != y.stock) | (x.hand != y.hand)).tolist()
        assert changed == sorted([ids[SRC], ids[CORE]])
        for u, ds, dh in ((SRC, -1, 1), (CORE, 1, 0)):
            i = ids[u]
            assert (
                int(x.stock[i] - y.stock[i]) == ds
                and int(x.hand[i] - y.hand[i]) % 3 == dh
            )
        if n == 20:
            for u in (SRC, CORE):
                bids = []
                for b in banks:
                    copy = deepcopy(b)
                    paid = []
                    while (ticket := LAB["BASE"]["PAY"](copy, ids[u])) is not None:
                        v = int(ticket[1])
                        i, j = ids[u], ids[v]
                        assert copy.words(i)[-1] % 8 == list(copy.near[i]).index(j)
                        assert copy.words(j)[-1] % 8 == 3 + list(
                            copy.priority[j]
                        ).index(i)
                        paid.append(v)
                    bids.append(paid)
                dates = [(int(b.credit[ids[u]]), int(b.debit[ids[u]])) for b in banks]
                print(width, first, second, u, dates, bids)
                if u == SRC:
                    assert len(bids[0]) + 1 == len(bids[1]) and bids[1][1:] == bids[0]
                else:
                    assert bids[0][:-1] == bids[1]


if __name__ == "__main__":
    assert __debug__
    for width in LAB["WIDTHS"]:
        for pair in (("both", "twoLeft"), ("right", "blank")):
            test(width, *pair)
