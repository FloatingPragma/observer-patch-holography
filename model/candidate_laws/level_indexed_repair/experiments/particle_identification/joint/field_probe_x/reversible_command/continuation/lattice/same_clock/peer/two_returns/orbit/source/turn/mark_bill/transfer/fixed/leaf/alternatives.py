"""Read P's four prior answers and the ordered pairs directly, without the wheel."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DIGEST = run_path(str(HERE / "check.py"))["DIGEST"]


def reader(lab, run):
    p, h, _, _, _, f, _ = lab["sites"]
    slot = 3 + lab["chart"][str(p)][1].index(f)
    ref = 3 + lab["chart"][str(p)][1].index(h)
    # Each intake is between runs of P's issues, even after the extra command.
    words = bytes.fromhex(run["words"][str(p)])
    rows = [bytes(row) for paid, row in groupby(words, lambda op: op < 3) if not paid]
    assert all(row.count(ref) == 1 for row in rows[:56])
    u, v, w, a, b = (int(slot in rows[i - 1]) for i in (37, 41, 45, 49, 55))
    assert u == v == w == a
    return w, a, b


def variation(x, y):
    return (
        sum(
            abs(Fraction(x[i], x.total()) - Fraction(y[i], y.total()))
            for i in x.keys() | y.keys()
        )
        / 2
    )


def inspect(lab):
    p = lab["sites"][0]
    panel = (1, 3) if p == 662994 else (3, 5)
    for command in (0, 1, 2):
        hist = []
        for early in (0, 1):
            rows = [reader(lab, lab["runs"][f"{g}{early}{command}"]) for g in panel]
            hist.append(Counter((a, b) for _, a, b in rows))
        tv = variation(*hist)
        assert tv == int(command == 1)
        if command == 1:
            assert hist == [
                Counter({(0, 1): 1, (1, 0): 1}),
                Counter({(0, 0): 1, (1, 1): 1}),
            ]
            for i in (0, 1):
                assert all(
                    sum(count for z, count in c.items() if z[i]) == 1 for c in hist
                )
            for prior in (0, 1):
                restricted = [
                    Counter({b: n for (a, b), n in c.items() if a == prior})
                    for c in hist
                ]
                assert variation(*restricted) == 1
        else:
            assert hist == [Counter({(1, 1): 1, (0, 1): 1})] * 2
        print(p, command, hist, "variation", tv)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    labs = json.loads(raw)
    assert [a["sites"][0] for a in labs] == [662994, 1728332]
    for lab in labs:
        assert set(lab["runs"]) == {
            f"{g}{e}{n}" for g, e, n in product(range(8), range(2), range(3))
        }
        inspect(lab)
