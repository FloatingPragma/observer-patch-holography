"""Two local train rates on complete blocks, including the distinct-radius test."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "cycles.py"))
A = Q(5, 13)
B = Q(145, 338)
LIMIT = Q(220, 27)


def blocks():
    # Use actual receipts of each observer, separately on all 104 laps.
    C["balance"]()
    panel = C["panel"]()
    assert [k for k, *_ in panel] == [[p, 0, 0, 0, 113, 118] for p in (False, True)]
    for key, *rows in panel:
        hits = []
        for x, (grant, _, *laps) in zip(C["MENU"], rows, strict=True):
            assert grant == [3, x, 10, 1040 - x] and len(laps) == 104
            total = dict.fromkeys(C["D"], 0)
            both = 0
            for words, _ in laps:
                n = {
                    u: sum(k >= 3 for k in bytes.fromhex(w))
                    for u, w in zip(total, words, strict=True)
                }
                both += n[8] == 3 * n[19] and n[23] == 3 * n[40]
                for u in total:
                    total[u] += n[u]
            assert total == C["predict"](x)[0]
            assert total[8] == 3 * total[19] and total[23] == 3 * total[40]
            hits.append(both)
        assert hits == [14, 7, 0, 0, 0]
        print("reverse", key[0], "laps with both ratios", hits)


def g2(q):
    assert q >= 1
    return (q * (q + 1)) ** 2 / (1 + q + q**2) ** 3


def classify(q, p):
    # q and p are the larger-to-smaller radii inferred from squared rates.
    assert q > 1 and p > 1
    ratio = g2(q) / g2(p)
    if 1 < ratio <= LIMIT**2:
        return 3
    if 1 < 1 / ratio <= LIMIT**2:
        return 10
    return None


def example(sign, reverse_h, reverse_l):
    # Two distinct roots for each of two different values of r-r^3.
    high = [Q(3, 7), Q(5, 7)][::reverse_h]
    low = [Q(5, 19), Q(16, 19)][::reverse_l]
    ends = (19, 8) if sign == 1 else (40, 23)
    other = (40, 23) if sign == 1 else (19, 8)
    radius = dict(zip(ends + other, high + low, strict=True))
    p = {i: r - r**3 for i, r in radius.items()}
    h, low_value = p[ends[0]], p[other[0]]
    assert p[ends[1]] == h and p[other[1]] == low_value and 1 < h / low_value < LIMIT
    assert (h**2, low_value**2) == (g2(Q(5, 3)), g2(Q(16, 5)))
    k = (h - low_value) / (1 / (B - A) - 1 / (B + A))
    m0 = h - k / (B - A)
    n0 = C["predict"](520)[0]
    slope = {i: Q(520 * row[1], n0[i]) for i, row in C["COEF"].items()}
    assert max(slope.values()) == A and min(slope.values()) == -A
    target = {i: m0 + k / (B - sign * a) for i, a in slope.items()}
    assert all(target[i] == p[i] for i in radius)
    assert all(low_value <= value <= h for value in target.values())
    source = 3 if sign == 1 else 10
    q, t = [
        max(radius[i] / radius[j], radius[j] / radius[i])
        for i, j in ((8, 19), (23, 40))
    ]
    assert classify(q, t) == source
    # All target values between the two endpoints have a root by continuity.
    for x in range(1041):
        z = Q(x - 520, 520)
        n, paid = C["predict"](x)
        f = Q(paid[source] - n[source], paid[source])
        m = m0 + k * sign * z / (1 + B * sign * z)
        assert m == m0 + k * (Q(39, 20) * f - 1) / (1 - B)
        assert 0 < m < low_value
        for i, value in target.items():
            assert (1 + B * sign * z) * (value - m) == Q(n[i], n0[i]) * (value - m0)
        for i, j in ((8, 19), (23, 40)):
            rate2 = (p[j] - m) / radius[j] / ((p[i] - m) / radius[i])
            assert rate2 == radius[i] / radius[j]


def check():
    blocks()
    assert (B + A) / (B - A) * (1 - A) / (1 + A) == LIMIT
    assert classify(Q(3), Q(3)) is None
    assert classify(Q(2), Q(32)) is None
    # At the upper ratio boundary the larger rate excursion must exceed this root.
    lo, hi = Q(453919, 100000), Q(453920, 100000)
    assert g2(lo**2) > g2(Q(1)) / LIMIT**2 > g2(hi**2)
    assert 1 / lo**3 < Q(107, 10000)
    for sign in (1, -1):
        for u in (1, -1):
            for v in (1, -1):
                example(sign, u, v)
    print("rate order and range checked for both source orientations")
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
