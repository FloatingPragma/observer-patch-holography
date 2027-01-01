"""Test the additional information at W after D shares a record."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(
    str(HERE.parents[1] / "experiments/tidal_shape/reply_area/endpoints/read.py")
)
census, flags = E["census"], E["flags"]


def change(h):
    """Redistribute the exterior outcomes within class 00."""
    if flags(h) != (0, 0):
        return F(0)
    return F(1) if h[2] is None else -F(1, 2)


def costs(tour):
    p = E["probabilities"](census(tour, lambda _: 1))
    assert E["geometry"](p) == (3, F(8, 3)) and p["volume"] == F(3, 55)
    wd = [k for k in p if isinstance(k, tuple) and k[0] == "WD"]
    assert len(wd) == 8
    for _, w, d in wd:
        assert p["WD", w, d] * (2 if w == "X" else 3) == p["W" + w]

    def by_d(prob):
        return tuple(sum(prob[k] for k in wd if k[2] == d) for d in (None, 0, 1))

    assert by_d(p) == (F(13, 55), F(21, 55), F(21, 55))
    # Only the joint entries can vary along this redistribution.
    residual = census(tour, change)
    assert all(v == 0 for k, v in residual.items() if k not in wd)
    assert by_d(residual) == (8, -4, -4)
    for t in (F(0), F(-1, 2), F(-499, 1000), F(1)):

        def slope(hidden):
            x, z = flags(hidden)
            return x - F(21, 16) * z + t * change(hidden)

        s = census(tour, slope)
        assert s["N"] == 0
        dp = {k: s[k] / F(55) for k in p}
        assert dp["volume"] == 0 and dp["bw"] == F(3, 55) and dp["ub"] == -F(21, 440)
        assert (dp["ub"] / dp["bw"]) ** 2 * p["bw"] / p["ub"] == F(441, 512)
        assert by_d(s)[0] == 5 + 8 * t
        assert s["UB"] == -F(21, 4)
        # Coefficients in 55 H'(W,D) grouped by identical joint frequencies.
        coeff = Counter()
        for k in wd:
            coeff[p[k] * 55] -= s[k]
        assert coeff == {5: -6, 8: 6}
        # A finite change along the same curve, on either side of the census.
        for a in (F(23, 8), F(25, 8)):
            c = (56 / (3 * a - 1) + 1) / 3

            def weight(h):
                x, z = flags(h)
                return (a - 2) ** x * (3 * (c - 2) / 2) ** z + t * (a - 3) * change(h)

            assert all(weight(h) > 0 for h, _ in tour)
            q = E["probabilities"](census(tour, weight))
            assert E["geometry"](q) == (a, c) and q["volume"] == F(3, 55)
            assert 55 * by_d(q)[0] == 13 + (5 + 8 * t) * (a - 3)


def log_bounds(x):
    # Twice the atanh series with a geometric upper bound on its tail.
    y = (x - 1) / (x + 1)
    assert 0 < y < 1
    n = 12
    lo = 2 * sum(y**j / j for j in range(1, 2 * n, 2))
    return lo, lo + 2 * y ** (2 * n + 1) / ((2 * n + 1) * (1 - y * y))


def target():
    l0, l1 = log_bounds(F(8, 5))
    b0, b1 = log_bounds(F(21, 13))
    z = F(141421356237, 10**11)
    zz = z + F(1, 10**11)
    assert z * z < 2 < zz * zz
    lo = 6 * l0 / b1 - F(21, 4) * F(21, 32) * zz
    hi = 6 * l1 / b0 - F(21, 4) * F(21, 32) * z
    assert F(10078677, 10**7) < lo < hi < F(10078678, 10**7)
    assert 6 * l0 > 5 * b1
    print("Required 55 p' between", float(lo), float(hi))


def main():
    raw = decompress((E["FOUR"] / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "264a80bc1e7e97ea3a82ae38d42497f719d4813bf87177f1c2fc5c1645bc4028"
    )
    count = 0
    for row in json.loads(raw):
        if row["funds"] != 5400:
            continue
        w, doors, words, n, overlaps = E["R"]["replay"](row)
        assert not overlaps
        states = E["R"]["trips"](doors, words, n)
        for start in (81, 136):
            tour = [E["sample"](s, doors, w) for s in states[start : start + 55]]
            assert len(set(tour)) == 55
            costs(tour)
            count += 1
    assert count == 24
    print(count, "tours, four redistributions, two finite changes each")
    target()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
