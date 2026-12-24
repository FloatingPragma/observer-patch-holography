"""Direct and spectral tests of rate comparisons, including a change of location."""

from fractions import Fraction as Q
import json
from pathlib import Path

import pytest

from .rate_reader import cosine, polynomial, shortest, slopes
from .rate_trial import collect


@pytest.mark.parametrize("control", [False, True])
def test_location_swap_and_hinge(control):
    root = Path(__file__).parent
    if control:
        root = root.parent / "hinge" / "packet_clock"
    observed = collect(control)
    assert observed == json.loads((root / "rates.json").read_text())
    for loaded, row in zip((1, 0), observed, strict=True):
        assert row["loaded"] == loaded
        for i, result in enumerate(row["reports"]):
            assert result["launch"] == 3 + (i == loaded)
            active = i == loaded and not control
            assert result["cosine"] == ("-3/4" if active else "-1")
            assert result["later"] == 8 and result["other_later"] == 0
            assert result["channels"] == [15] * 5 and result["moments"] == 15
            assert result["complementary"] == 15
            assert result["speed_squared"] == ("4/49" if active else "1/9")
            assert result["other_squared"] == ("1/49" if active else "1/9")
            assert result["remaining"] == 3
            expected = [1, 1, 0, -1, 0, 1, 1] if active else [1, 0, "-2/3", 0, 1]
            assert result["recurrence"] == list(map(str, expected))


def pair_response(q, x, n):
    # Work in the quotient A^2=-x. Keep retained inputs explicitly.
    # A two-vector stores even and odd coefficients of A.
    s = [Q(3 * q), Q(0)]
    b = [Q(0), Q(0)]
    u = [Q(6), Q(0)]
    observed = []
    for t in range(n):
        if not t:
            y = [Q(0), Q(6 - q)]
        else:
            y = [-x * u[1] + 3 * old[0] - s0[0], u[0] + 3 * old[1] - s0[1]]
        observed.append(y[0] / (3 * q))
        s0, s = s, y
        b = [a - r for a, r in zip(u, b)]
        old = u
        u = [2 * (v + (q - 3) * r) / q for v, r in zip(s, b)]
    return tuple(observed)


def test_separate_propagation_calculation():
    for q in (3, 4, 5):
        for x in (0, Q(1, 100), 1, 3, 5, 6):
            f, _ = polynomial(q, x, 30)
            assert f == pair_response(q, x, 30)
        f, g = polynomial(q, 0, 30)
        c = cosine(f[:4])
        assert c == Q(-3, q)
        assert slopes(c, f, [v / 3 for v in g]) == (
            Q(4, (3 + q) ** 2),
            Q(1 if q != 3 else 4, (3 + q) ** 2),
        )
        with pytest.raises(ValueError):
            slopes(c, f, [Q(1)] + [v / 3 for v in g[1:]])
    with pytest.raises(ValueError):
        cosine([1] * 4)
    with pytest.raises(ValueError):
        shortest([0] * 12)


def test_second_branch_and_rate_exclusion():
    # The stationary minimum and the acoustic coefficient have a mismatch
    # already with rational intervals and the lower bound pi > 3.
    def phi(q, c):
        return (1 - c) * (3 + q * c) ** 2 / (1 + c)

    for q, lo, hi in ((3, Q(-3, 5), Q(-1, 2)), (4, Q(-1, 3), Q(-3, 10))):
        assert phi(q, lo) < 6 < phi(q, hi)
        bound = 18 if q == 3 else Q(12 * q, 3 + q * lo)
        assert Q(3, bound) > Q(4, (3 + q) ** 2)
        # Reconstruct the derivative at either end by exact interpolation
        # of the independent propagation calculation in x.
        for end in (0, 6):
            _, g = polynomial(q, end, 15)
            rows = [pair_response(q, end + j, 15) for j in range(8)]
            total = [Q(0)] * 15
            for order in range(1, 8):
                rows = [[x - y for x, y in zip(u, v)] for u, v in zip(rows[1:], rows)]
                total = [
                    a + Q((-1) ** order, order) * b for a, b in zip(total, rows[0])
                ]
            assert tuple(total) == g
