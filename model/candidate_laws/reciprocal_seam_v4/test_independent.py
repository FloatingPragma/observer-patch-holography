"""Independent predictions for terminal holder records on a settled path.

Each comparison uses a fresh launch. Only the final address probabilities
enter the checks. No simulator basis, diagonalization or link update is used
to compute the predictions.
"""

from cmath import exp
from math import cos, hypot, pi, sin, sqrt

import pytest

from .dynamics import Sector

G = pi / 4
PATH = ((0, 16), (16, 12))
LOWER = {0: 5, 16: 1, 12: 1}
# The lower starts at 0, passes 16 and reaches 12. Reports list 0, 12, 16.
WORDS = ((5, 1, 1), (1, 1, 5), (1, 5, 1))


def _check_reports(actual, expected):
    assert actual.keys() == expected.keys()
    assert min(actual.values()) >= 0
    assert sum(actual.values()) == pytest.approx(1, abs=2e-12)
    for word, p in expected.items():
        assert actual[word] == pytest.approx(p, abs=2e-12)


@pytest.mark.parametrize("initial", [-2, -1])
def test_single_edge_beats(initial):
    """The complementary endpoint reads the same move on 0–16."""
    sector = Sector(edges=PATH[:1], labels={0: 5, 16: 1}, flux=(initial,))
    # The left stock changes from -3 to +1 thirds. Subtracting the mean
    # price leaves diagonal entries ±half_gap and exchange magnitude G.
    half_gap = ((initial + 4) ** 2 - initial**2) / 216
    rate = hypot(G, half_gap)
    for n in (0, 1, 2, 4, 13, 64):
        moved = (G * sin(n * rate) / rate) ** 2
        expected = {(5, 1): 1 - moved, (1, 5): moved}
        _check_reports(sector.simultaneous(n), expected)
        _check_reports(sector.distribution(n), expected)


def _path_probabilities(n):
    """Residues of the first resolvent column on 0 → 16 → 12.

    The links are (-2,-1), (2,-1), (2,3) along the path. After removing
    5/108, the three diagonal entries are G, 2G, G+d. Neighbour entries
    are -G. The poles lie in three disjoint sign-changing intervals.
    """
    d = (13 - 5) / 108

    def cubic(x):
        return x**3 - (4 * G + d) * x**2 + 3 * G * (G + d) * x - d * G**2

    amplitudes = [0j] * 3
    for lo, hi in ((0, G), (G, 2 * G), (2 * G, 4 * G)):
        assert cubic(lo) * cubic(hi) < 0
        for _ in range(60):
            x = (lo + hi) / 2
            if cubic(x) == 0:
                break
            if cubic(x) * cubic(lo) > 0:
                lo = x
            else:
                hi = x
        derivative = 3 * x**2 - 2 * (4 * G + d) * x + 3 * G * (G + d)
        column = ((x - 2 * G) * (x - G - d) - G**2, -G * (x - G - d), G**2)
        for k, value in enumerate(column):
            amplitudes[k] += exp(-1j * n * x) * value / derivative
    return {word: abs(a) ** 2 for word, a in zip(WORDS, amplitudes, strict=True)}


def test_simultaneous_three_holders_and_stale_links():
    path = Sector(edges=PATH, labels=LOWER, flux=(-2, -1))
    # Reversing both local sign conventions leaves all observations invariant.
    reverse = Sector(edges=((16, 0), (12, 16)), labels=LOWER, flux=(2, 1))
    for n in (0, 1, 2, 3, 8, 13, 64):
        expected = _path_probabilities(n)
        _check_reports(path.simultaneous(n), expected)
        _check_reports(reverse.simultaneous(n), expected)

    # Holding both links at their launch values makes the price common.
    # The isolated resonant edge cannot detect this error. The path can.
    far = path.simultaneous(13)[WORDS[2]]
    stale = abs(1 / 3 - exp(-13j * G) / 2 + exp(-39j * G) / 6) ** 2
    assert stale - far > 0.11
    assert path.simultaneous(8)[WORDS[2]] > 0.005  # Stale links predict zero.


def test_simultaneous_signal_beyond_one_neighbour():
    """Finite-range generators need not yield a one-hop record update.

    Change only a colour at 0. The three charge readings and both links
    are identical in the two launches. The electric term is common since
    every exchange is between colours carrying +1 third. The path modes
    have frequencies 0, G and 3G with endpoint weights 1/3, -1/2, 1/6.
    """
    p = (7 - 4 * sqrt(2)) / 18
    assert p > 0.0746
    at_12 = []
    matched = []
    for colour in (2, 3):
        sector = Sector(edges=PATH, labels={0: colour, 16: 1, 12: 1}, flux=(-2, -1))
        report = sector.simultaneous(1)
        _check_reports(
            report,
            {
                (colour, 1, 1): 1 - p - 2 * (1 - cos(3 * G)) / 9,
                (1, 1, colour): 2 * (1 - cos(3 * G)) / 9,
                (1, colour, 1): p,
            },
        )
        at_12.append(sum(w for word, w in report.items() if word[1] == 2))
        layer = sector.distribution(1)
        matched.append(sum(w for word, w in layer.items() if word[1] == 2))
    # A single one-neighbour update could not change this local marginal.
    assert matched == pytest.approx([0.0, 0.0], abs=2e-12)
    assert at_12 == pytest.approx([p, 0.0], abs=2e-12)


@pytest.mark.parametrize("reverse", [False, True])
def test_alternating_local_beats(reverse):
    """Two analytic edge rotations and the price of the inactive address.

    With 16–12 first, observer 12 has to wait one more record to see a
    lower from 0. Both orders accrue the full field cost on each layer.
    """
    order = slice(None, None, -1 if reverse else 1)
    path = Sector(edges=PATH[order], labels=LOWER, flux=(-2, -1)[order])
    d = 8 / 108  # Extra diagonal at 12 after cancelling 5/108 everywhere.
    rate = hypot(G, d / 2)
    turn = sin(rate) / rate
    u = cos(rate) + 0.5j * d * turn
    v = 1j * G * turn
    phase = exp(-1j * (G + d / 2))
    a, b, c = 1, 0, 0
    for n in range(65):
        if n in (0, 1, 2, 3, 8, 13, 64):
            predicted = {
                word: abs(x) ** 2 for word, x in zip(WORDS, (a, b, c), strict=True)
            }
            _check_reports(path.distribution(n), predicted)
        if (n + int(reverse)) % 2 == 0:
            a, b, c = (
                (a + 1j * b) / (1 + 1j),
                (b + 1j * a) / (1 + 1j),
                exp(-1j * d) * c,
            )
        else:
            b, c = phase * (u * b + v * c), phase * (v * b + u.conjugate() * c)
    arrival = 3 if reverse else 2
    assert path.distribution(arrival - 1)[WORDS[2]] < 1e-20
    assert path.distribution(arrival)[WORDS[2]] == pytest.approx(
        abs(v) ** 2 / 2, abs=2e-12
    )
    # Frozen links give resonant transfer with a 1/4 second hop.
    assert abs(v) ** 2 / 2 < 0.2499

    # A stronger stale-link control keeps both partial exchanges but drops
    # their electric shifts. Their phases then share one common reference.
    x, y, z = 1, 0, 0
    for j in range(13):
        if (j + int(reverse)) % 2:
            y, z = (y + 1j * z) / (1 + 1j), (z + 1j * y) / (1 + 1j)
        else:
            x, y = (x + 1j * y) / (1 + 1j), (y + 1j * x) / (1 + 1j)
    stale = abs(z) ** 2
    assert stale == pytest.approx(981 / 4096, abs=1e-14)
    assert stale - path.distribution(13)[WORDS[2]] > 0.028
