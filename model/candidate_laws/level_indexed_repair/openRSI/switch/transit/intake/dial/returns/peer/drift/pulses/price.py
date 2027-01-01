"""How expensive can a single prefix entry be if flight must increase?"""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

RADAR = Path(__file__).resolve().parents[4] / "radar"
D = run_path(str(RADAR / "dispatch.py"))
EXPECTED = "88b80433f13e6611850e16483a3778e2e8cf3989a9743e1500f12b10839faea9"


def price(row, c, p, weak):
    """Use f(X)=c sum(X) and the midpoint of the admissible origin interval."""
    a, b, low, high = row[:4]
    x = [i * p + c * sum(z) for i, z in enumerate(a)]
    y = [j + c * sum(z) for j, z in enumerate(b, 1)]
    left = max(y[j - 1] - x[i] for i, j in enumerate(low) if j)
    right = min(y[j - 1] - x[i] for i, j in enumerate(high) if j)
    origin = (left + right) / 2
    margin = D["minimum"](row, p, 1, origin, c, c)
    if weak:
        assert margin >= 0
    else:
        assert margin > 0
    # At limiting dispatch dates B15 and B17, the flights are both
    # nonnegative and differ by the claimed amount.
    f12 = x[11] + origin - y[14]
    f14 = x[13] + origin - y[16]
    assert f14 - f12 == 2 * (p - 1)
    if weak:
        assert min(f12, f14) >= 0
    else:
        assert min(f12, f14) > 0


def test(key, row):
    a, b, lo, hi = row[:4]
    assert len(a) == 14 and len(b) == 17 and lo[11:] == [15, 16, 16]
    assert hi[10] <= 15 and hi[11] == 16 and hi[12] == 17 and not hi[13]
    assert a[11] == b[14] and a[13] == b[16]
    if key.endswith("reverse-131"):
        lines = [(5, 19)]
    elif key.endswith("reverse-170"):
        lines = [(2, 18 if key.startswith("B/") else 24)]
    elif key.endswith("move-27-71"):
        lines = [(3, 24), (2, 20)]
    else:
        lines = [(5, 1)]
    for i, n in lines:
        assert hi[i - 1] == i + 2
        change = tuple(y - x for x, y in zip(a[i - 1], b[i + 1], strict=True))
        assert min(change) >= 0 and sum(change) == n
        if n == 1:
            assert change == (0, 1, 0, 0)

    def slope(c, i, n):
        return 1 + (1 - n * c) / (12 - i)

    threshold = 1 / F(lines[-1][1])
    corners = [F(0), threshold]
    if len(lines) == 2:
        corners.insert(1, F(1, 60))
    for j, (i, n) in enumerate(lines):
        for c in corners[j : j + 2]:
            p = slope(c, i, n)
            assert p == max(slope(c, h, m) for h, m in lines)
            price(row, c, p, True)
            price(row, c, p + F(1, 1000), False)
    # Interpolating from the threshold into this example yields a
    # negative difference for every larger allowance.
    price(row, threshold + F(1, 20), F(999, 1000), False)
    # Same relative rate on every purchase, with the same unit price.
    for c in (F(0), F(1)):
        p = (8 - c) / 7
        price(row, c, p, True)
        price(row, c, p + F(1, 1000), False)
    price(row, F(21, 20), F(999, 1000), False)
    return threshold


def main():
    assert D["SUMMARY"] == EXPECTED
    data = D["archive"]("compared", EXPECTED)
    positive = {}
    for group in ("dispatch", "watches"):
        for k, r in data[group].items():
            if r[5]:
                setting = D["setting"](group, k)
                assert positive.setdefault(setting, (k, r)) == (k, r)
    assert len(positive) == 64
    counts = Counter(test(k, r) for k, r in positive.values())
    assert counts == {F(1): 55, F(1, 19): 3, F(1, 20): 3, F(1, 24): 2, F(1, 18): 1}
    for bound, n in sorted(counts.items()):
        print(bound, n)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
