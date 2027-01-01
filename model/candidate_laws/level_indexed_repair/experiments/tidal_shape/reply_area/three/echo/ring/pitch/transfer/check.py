"""Test an apparent positive transfer on two disjoint parts of observer 8's book."""

from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parents[1]
CHECK = run_path(str(ROOT / "check.py"))


def signed(row, p):
    """Retain all ordered receipts and issues between successive intake starts."""
    expected, _ = CHECK["native"](row, 960)
    (_, slots), _ = CHECK["R"]["normalize"](row)
    sponsor, left, right = (slots[1][i] for i in (0, 2, 6))
    groups = groupby(bytes.fromhex(row["free"][1]), lambda x: x >= 3)
    blocks, d = [], []
    for _ in range(960):
        incoming, items = next(groups)
        a = bytes(items)
        outgoing, items = next(groups)
        b = bytes(items)
        assert incoming and not outgoing and len(a) == len(b)
        assert a.count(sponsor) == 1
        blocks.append((a, b))
        d.append(a.count(left) - a.count(right))
    assert blocks[64 + p :] == blocks[64:-p]
    assert tuple(d[64 : 64 + p]) == expected
    return d


def moments(d, period, first, count):
    # Every term uses two actual consecutive marks. No wrap or extrapolation.
    def y(i):
        return d[i] + d[i + 1]

    origins = range(first - 1, first - 1 + period)
    assert sum(y(i) for i in origins) == 0
    return [F(sum(y(i) * y(i + 6 * j) for i in origins), period) for j in range(count)]


def forecast(c):
    a, b, d, e = c
    # H, K and H-K positive definite. H^-1 K is a positive contraction in H.
    det = a * d - b * b
    assert a > b > 0 and det > 0 and b * e > d * d and (a - b) * (d - e) > (b - d) ** 2
    return (d**3 - 2 * b * d * e + a * e * e) / det


def main():
    raw = decompress((ROOT / "free.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "4977dedcb3c214f45f6045630619d878058382d6bad297392d98011a29781186"
    )
    rows = json.loads(raw)
    assert len(rows) == 32
    examples = []
    for old, new in zip(rows[::2], rows[1::2], strict=True):
        assert all(old[k] == new[k] for k in ("level", "priority", "seed", "start"))
        pair = signed(old, 40), signed(new, 51)

        def sample(first, count):
            u = moments(pair[0], 40, first, count)
            v = moments(pair[1], 51, first, count)
            return [(a + b) / 2 for a, b in zip(u, v, strict=True)]

        early = sample(65, 4)
        bound = None
        if old["level"] == 202 and old["seed"] == 1486 and not old["start"]:
            bound = forecast(early)
        later = sample(609, 39)
        assert early == later[:4]
        assert later[17] > later[3] and later[20] > later[3]
        assert later[1] + later[38] == later[18] + later[21]
        if bound is not None:
            assert later[4] < bound
            examples.append((*early, bound, later[4], later[17], later[20]))

    (result,) = set(examples)
    assert len(examples) == 2
    assert result == (
        F(1121, 2040),
        F(239, 680),
        F(95, 408),
        F(27, 170),
        F(4157371, 37507440),
        F(67, 816),
        F(191, 510),
        F(227, 680),
    )
    print("16 pairs with both returns above lag 3 and the four-lag equality.")
    print("Bounded Level 202, seed 1486, both priorities")
    print("C0..3, lower bound, C4, C17, C20:", *result)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
