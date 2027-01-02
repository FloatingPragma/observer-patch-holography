"""Shared optical directions with a fixed departure from antipodality."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPT = run_path(str(HERE / "optical.py"))
Interval = OPT["Interval"]
NAMES = ("A47", "D47", "F", "G", "H", "I", "J")
# h_A,h_B,Re(t_A),Re(t_B),Im(t_A),Im(t_B) in units of 10^-8.
# Fits chosen numerically. Verification below uses rational enclosures.
FITS = (
    (
        False,
        ("++", "--"),
        150,
        (45749106, 56253766, 52596740, -42886251, 43248014, -9745455),
    ),
    (
        False,
        ("++", "+-"),
        260,
        (12541689, 11930974, 50990703, 5668353, 23840613, 86725632),
    ),
    (
        True,
        ("++", "+-"),
        260,
        (10797997, 23048067, 50353729, 9066654, 23427304, 87325649),
    ),
    (
        False,
        ("++", "++"),
        400,
        (24419653, 32514777, 50691101, 29398215, 37678627, -30401079),
    ),
    (
        True,
        ("++", "++"),
        400,
        (9376436, 23052366, 43487780, 26561434, 26798480, -22538129),
    ),
)


def observation(result):
    _, G, counted = result

    def rate(i, j, k):
        # Recover the measured return rates from the checked star response.
        return G[i][i] - G[i][j] * G[i][k] / G[j][k]

    first, r, last = rate(0, 1, 2), rate(1, 0, 2), rate(2, 0, 1)
    left, right = rate(3, 1, 4), rate(4, 1, 3)
    assert OPT["FRAMES"]["model"]((first, last, left, right)) == G
    assert left == F(144, 329) and 1 / r + left + right == 3
    assert counted[7] == F(1, 5)
    return OPT["panel"](counted), r, (first + r + last) / 3


def test(rows, paid, signs, k, sky):
    h, height_b, a, b, c, d = sky
    assert min(h.lo, height_b.lo, k) > 0
    angles = {}
    worst = 0
    for name, (pair, r, receipts) in rows.items():
        p = OPT["products"](pair)[signs]
        ratio = receipts if paid else F(1)
        m = r * h / (height_b * ratio)
        for site, sign, height, x, y, scale in (
            (0, signs[0], h, a, c, m),
            (1, signs[1], height_b, b, d, 1 / m),
        ):
            R, u, v = pair[site][sign]  # fixed positive imaginary part
            q = (u - x) * (u - x) + (v - y) * (v - y)
            target = (1 + k * k) * p * scale
            base = height * height + q + R * R * (k * k)
            cosine = (target - base) / (2 * k * R * q.root())
            assert -1 < cosine.lo <= cosine.hi < 1, (name, site, signs, paid)
            worst = max(worst, abs(cosine.lo), abs(cosine.hi))
            s = 2 * height * height / target
            assert 0 < s.lo <= s.hi < 2
            angles[name, site] = s
    assert len(angles) == 14
    print(
        "receipts" if paid else "turns",
        signs,
        k,
        "max |cos| in ppm below",
        worst * 10**6 // 1 + 1,
    )
    return angles


def compare(records):
    rows = dict(zip(NAMES, map(observation, records), strict=True))
    assert rows["F"][1] == rows["G"][1] == F(658, 1357)
    for paid, signs, parts, data in FITS:
        sky = tuple(Interval(F(n, 10**8)) for n in data)
        test(rows, paid, signs, F(parts, 10**6), sky)

    g = 1 - Interval(F(1, 5)).root()
    h, x, y = OPT["shape"](g, g, g)
    sky = (h, h, x, x, -y, -y)
    summary = []
    for k in (F(3, 5), F(1)):
        for paid in (False, True):
            angles = test(rows, paid, ("--", "--"), k, sky)
            ratio = angles["G", 0] / angles["F", 0]
            assert ratio.lo > 1 if paid else ratio.hi < 1
            summary.append(ratio.digits())
    print("G / F at 33 in 1e-8", summary)
    assert summary == [99994954, 100002347] * 2
    return summary


def check():
    seven = run_path(str(HERE / "seven.py"))
    assert seven["NAMES"] == NAMES
    return compare(seven["check"]())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
