"""Check the bounds against the angular readings and two passing geometries."""

import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.rotating_rim.price import (
    B,
    PITCH,
    lower_area,
    positive_minors,
    recorded_squares,
    verify,
)


def test_price_bracket():
    verify()
    rounded = recorded_squares(22).applyfunc(lower_area)
    assert PITCH * rounded == sp.Matrix(
        [[494505, 676171, 662944], [569679, 300000, 662944], [569679, 676171, 423948]]
    )


def test_common_price_can_work():
    # The symmetric optical star and the marked wave weights both cancel exactly.
    for squares in (recorded_squares(59), 4 * sp.ones(3) - 3 * sp.eye(3)):
        assert not positive_minors(squares.applyfunc(lower_area))
        area = squares.applyfunc(sp.sqrt)
        gap = area[0, 1] - area[0, 0]
        assert gap > 0 and (area + gap * sp.eye(3)) * B == sp.zeros(3, 2)
