"""Second visit to 796, independent four-path calculation on the matched words."""

from collections import Counter

from mpmath.ctx_iv import MPIntervalContext

from . import eligibility, stress


def test_two_signatures():
    panel = stress.panel()
    words = eligibility.groups(panel)
    assert len(words) == 432
    matched = Counter(
        (f[0], f[3], f[4], f[8], f[10])
        for f in words
        if f[11] == -3 and f[:11] + (0,) + f[12:] in words
    )
    assert matched == {(0, 0, 3, 0, 0): 70, (0, 0, 3, 0, 4): 28}

    iv = MPIntervalContext()
    iv.dps = 40
    g = iv.pi / 4
    w = iv.sqrt(g**2 + iv.mpf(1) / 576)
    first = (g * iv.sin(w) / w) ** 6

    def stay(x, y):
        a, b = iv.mpf(x), iv.mpf(y)
        d = (b - a) / 24
        freq = iv.sqrt(g**2 + d**2)
        return iv.exp(-1j * (g + (a + b) / 24)) * (
            iv.cos(freq) + 1j * d * iv.sin(freq) / freq
        )

    # The field on 1118 -> 1119 affects a stay, even though no contributing
    # trajectory ever takes that turn. A full intervening mark kills the contrast.
    for e, rates in (
        (0, ("0.312142700262408", "0.137755138027170")),
        (4, ("0.314607993737612", "0.140063025671173")),
    ):
        root = stay(0, 1) ** 2 * stay(0, 1 + iv.mpf(2 * e) / 3)
        middle = stay(1, 0) ** 2 * iv.exp(-0.25j) * stay(1, 2)
        marked = []
        for sign, expected in zip((1, -1), rates, strict=True):
            near = stay(0, 1) * stay(0, sign)
            leaf = stay(sign, 0) * iv.exp(-1j * iv.mpf(5 * sign) / 12)
            paths = (root, middle, near, leaf)
            second = first * abs(sum(paths)) ** 2
            assert abs(second - iv.mpf(expected)) < iv.mpf("1e-14")
            marked.append(first * sum(abs(z) ** 2 for z in paths))
        assert abs(marked[1] - marked[0]) < iv.mpf("1e-30")
