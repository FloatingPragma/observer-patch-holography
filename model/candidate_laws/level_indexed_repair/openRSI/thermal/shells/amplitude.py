"""Release and train predictions from the native counts, with exact controls."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TRAINS = run_path(str(HERE / "bearings.py"))
A = Q(5, 13)
W = Q(2, 5)
LOW, HIGH = Q(52, 165), Q(100, 273)
DELTA = Q(39, 55)
REL = Q(52, 173)


def fit(rows, b, c):
    # Construct lambda=0 fits. For the negative control, allow signed M.
    t = {i: (b - a) / (2 * (c - b)) for i, a in ((19, A), (40, -A))}
    assert min(t.values()) > 0
    assert A * (t[40] + t[19]) / (t[40] - t[19]) == b
    assert b + A / (t[40] - t[19]) == c
    r = {i: 2 + 1 / d for i, d in t.items()}
    # Complete the eight squared-duration rows using the measured coefficients.
    for i in TRAINS["ROWS"]:
        slope = Q(rows[-1][i], rows[5][i]) - 1
        r[i] = 2 + 2 * (c - b) / (b - slope)
        assert r[i] > 2
    gain2 = {i: (1 - 2 / u) / rows[5][i] for i, u in r.items()}
    j, d, m = {}, {}, {}
    for k, n in enumerate(rows):
        z = Q(k - 5, 5)
        duration2 = 1 + b * z
        m[z] = (1 + c * z) / duration2
        for i, u in r.items():
            f = 1 - 2 * m[z] / u
            assert f > 0 and duration2 * f == gain2[i] * n[i]
            if i in t:
                j[i, z] = m[z] / u**3
                d[i, z] = m[z] / (u * f)
                assert d[i, z] == t[i] * (1 + c * z) * 156 / n[i]

    # Derive A directly from the 8->3 endpoint factors.
    train = (r[8] - 2 * m[-W]) / (r[3] - 2 * m[-W])
    assert Q(7, 32) < train < Q(409, 864) or train > Q(193, 128)
    assert 32 * train == 7 + 25 * d[40, -W] / d[19, -W]
    chi = A * W * (48 * train + 17) / (48 * train - 38)
    assert chi == b * W
    response = {}
    for i, a in ((19, A), (40, -A)):
        h2 = (1 - 2 / r[i]) / r[i] ** 2
        u, v = j[i, 0] - j[i, -W], j[i, W] - j[i, 0]
        assert (u - v) / (u + v) == chi
        response[i] = (u + v) / h2
        assert response[i] == (chi - W * a) / (1 - chi**2)
        assert (u + v) * r[i] ** 3 == m[W] - m[-W]
    gap = response[40] - response[19]
    assert response[19] * response[40] > 0 and LOW < gap < HIGH
    i = max(t, key=t.get)
    p = W if b > 0 else -W
    hi, lo = d[i, p], d[i, -p]
    return gap, hi - lo, (hi - lo) / (hi + lo), min(m.values()), m[-W]


def check():
    rows = TRAINS["books"]()
    TRAINS["factors"](rows)
    for k, n in enumerate(rows):
        assert (n[19], n[40]) == (96 + 12 * k, 216 - 12 * k)
    assert LOW == 2 * A * W / (1 - (A * W) ** 2)
    assert HIGH == 2 * A * W / (1 - W**2)
    assert DELTA == LOW * (1 + A) / (1 - A)
    assert REL == 2 * A * W / (1 + (A * W) ** 2)
    for s in (-1, 1):
        for n in (10, 1000, 10**7):
            e = Q(1, n)
            for b, c in ((A + e, 1), (1 - e, 1), (A + e, A + 2 * e)):
                gap, delta, relative, floor, _ = fit(rows, s * b, Q(s * c))
                assert floor >= 0 and delta > DELTA and relative > REL
                if b == 1 - e:
                    assert HIGH - gap < e
                else:
                    assert gap - LOW < e
                    if c == 1:
                        assert delta - DELTA < 4 * e
                    else:
                        assert relative - REL < 2 * e
    _, delta, _, floor, left = fit(rows, Q(1, 2), Q(2))
    assert floor < 0 < left and delta < DELTA


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
    print(
        "Both priorities and 11 purchases checked. Release and train values are conditional."
    )
