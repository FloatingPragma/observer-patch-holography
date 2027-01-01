"""Seven comparisons using A's paid writer records and D's first receipt."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
Q = R["D"]["Q"]
PAD = tuple(product(range(2), repeat=3))


def answers(axis, pad, native, dependent=False):
    rows = []
    for minus in range(2):
        for v, f in Q["enroll"](axis, minus):
            cfg = R["D"]["lift"](v, f, v & 1 if dependent else pad[0], *pad[1:])
            u, a, b = cfg[0]
            # The three A writer orders are legible on their first two entries.
            da = (-1) ** (u ^ a)
            db = (-1) ** (u ^ b)
            first = (-1) ** native[3, cfg[3], 0, 0]
            second = (-1) ** native[3, cfg[3], 0, 1]
            rows.append(
                (da, db, da * db, da * first, db * first, da * db * first, da * second)
            )
    return tuple(F(sum(c), len(rows)) for c in zip(*rows, strict=True))


def check():
    native, reports = R["archive"]()
    for case in PAD:
        assert reports[case] == case[1:]
    differences = []
    for r, p, q in PAD:
        left = answers(0, (r, p, q), native)
        right = answers(4, (r, p, q), native)
        s, t, w = ((-1) ** k for k in (p, q, r))
        factors = (s, t, s * t, w * s, w * t, w * s * t, w)
        got = tuple(x - y for x, y in zip(left, right, strict=True))
        assert got == tuple(
            F(c * a, 4)
            for c, a in zip((-1, -2, 1, -1, -2, 1, -1), factors, strict=True)
        )
        differences.append(got)
    # Orthogonality plus normalization gives full rank. Keep a biased
    # subcensus for every missing comparison and check all six others.
    obs = list(zip(*differences, strict=True))
    for i, x in enumerate(obs):
        assert sum(x) == 0
        keep = [k for k, z in enumerate(x) if z == x[0]]
        assert len(keep) == 4
        for j, y in enumerate(obs):
            assert (sum(a * b for a, b in zip(x, y, strict=True)) != 0) == (i == j)
            assert (sum(y[k] for k in keep) != 0) == (i == j)
    assert [PAD[k] for k, d in enumerate(differences) if d[5] > 0] == [
        t for t in PAD if sum(t) % 2 == 0
    ]
    # A correlated source can pass all seven equalities. Then D's U
    # mark alone separates the two pools.
    correlated = []
    for axis in (0, 4):
        columns = zip(*(answers(axis, pad, native, True) for pad in PAD), strict=True)
        correlated.append(tuple(sum(col) / 8 for col in columns))
        read = []
        for v, f in Q["enroll"](axis):
            cfg = R["D"]["lift"](v, f, v & 1, 0, 0)
            read.append(native[3, cfg[3], 0, 0])
        assert F(sum(read), len(read)) == (F(3, 4) if not axis else F(5, 8))
    assert correlated[0] == correlated[1] == (0, 0, 0, 0, 0, 0, 1)
    print(
        "Seven independent contrasts and seven controls. A common independent source requires 1/8 per additional order triple."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
