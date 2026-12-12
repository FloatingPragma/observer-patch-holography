"""Independent finite controls for the order comparison and clock inverse."""

from fractions import Fraction as F
from itertools import product

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import supplier_echo as echo


def test_receipts_and_corner_control():
    assert echo.check() == (6, F(58, 3))
    assert echo.incompatible_gaps((-1, 1), F(1, 3))
    # With one common triple of corners, the listener cannot give this witness.
    assert not echo.incompatible_gaps((-1, 1), 1)
    with pytest.raises(ValueError, match="digest"):
        echo.receipt(echo.BALANCE / "supplier.json", echo.LISTENERS)


def test_periodic_hexagons():
    """A closed test chart of 16 unit faces, independent of the archived camera."""
    faces = list(product(range(4), repeat=2))
    links = [((i, j), ((i+x) % 4, (j+y) % 4)) for i, j in faces
             for x, y in [(1, 0), (0, 1), (-1, 1)]]
    curl = np.array([[int(a == f) - int(b == f) for f in faces] for a, b in links],
                    dtype=object)
    h = F(1, 3)
    ah, ab, tap = (links.index(edge) for edge in
                   [((0, 0), (1, 0)), ((1, 0), (0, 1)), ((3, 0), (0, 0))])
    kick = np.zeros(len(links), dtype=object)
    kick[ah], kick[ab] = 3, -3
    blank = np.zeros(len(faces), dtype=object)

    def advance(e, b, reflect=False):
        if reflect:
            e, b = e - h*(curl @ b), -b
        b = b - h*(curl.T @ e)
        return e + h*(curl @ b), b

    e, b = advance(kick, blank, reflect=True)
    assert (e[ah]-3, e[ab]+3, e[tap]) == (-1, 1, F(1, 3))
    e, b = advance(e, b, reflect=True)
    assert np.array_equal(e, kick) and np.array_equal(b, blank)

    e, b, previous = kick, blank, (0, 0)
    for n in range(1, 25):
        e, b = advance(e, b)
        r = e - kick
        current = r[ah], r[ab]
        q = r @ r + b @ b - h*(r @ curl @ b)
        assert any(b) and q == echo.local_form(previous, current) > 0
        if n == 1:
            assert (*current, r[tap], q) == (-1, 1, F(1, 3), 6)
        if n == 2:
            assert q == F(58, 3)
        previous = current

    # Mode overlap from the full chart, independent of the local inverse.
    u, s, _ = np.linalg.svd(curl.astype(float), full_matrices=False)
    weights = (u.T @ kick.astype(float))**2
    omega = s * np.sqrt(1 - s**2 / 36)
    active = s > 1e-10
    loss = np.sum((s[active]/3)**2 * weights[active] / (72*omega[active]))
    lower, upper = echo.visibility_bounds(*echo.check())
    assert 0.95582 < lower < np.exp(-loss) < upper < 0.96552


def test_clock_settings():
    # Supplied action and clock controls in rational units.
    upper, lower, double = 5, 7, 9

    def panel(h, b, held, sent, donor):
        return h, b, h*held + b*sent - b*donor

    same = panel(1, 1, upper, lower, double)
    u = panel(2, 1, upper, lower, double)
    l = panel(2, 1, lower, upper, double)
    assert echo.invert(same, u) == (upper, lower-double)
    assert echo.invert(same, l) == (lower, upper-double)
    for h, b in [(1, 1), (2, 1), (1, 3)]:
        assert panel(h, b, upper, lower+2, double+2) == panel(h, b, upper, lower, double)
        moved = panel(h, b, upper+2, lower+2, double+4)
        assert moved[2] - panel(h, b, upper, lower, double)[2] == 2*(h-b)
    with pytest.raises(ValueError, match="Proportional"):
        echo.invert(same, panel(2, 2, upper, lower, double))
