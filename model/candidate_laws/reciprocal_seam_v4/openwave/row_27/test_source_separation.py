import json
import sympy as sp
import numpy as np

from . import source_separation as s


def test_exact_dimension_and_counterfeit():
    g, h, k = sp.symbols("g h k")

    def matrix(h):
        v = 1 - g - h
        return sp.Matrix(
            [
                [v, 0, h, 0, g, 0],
                [0, v, 0, h, 0, g],
                [0, 0, 4 * h / 3, 0, 8 * g / 3, 4 * g / 3],
            ]
        )

    assert (
        sp.factor(matrix(h).col_join(matrix(k)).det())
        == 16 * g**2 * (g - 1) * (h - k) ** 3 / 9
    )
    # A change of either direction or first arrival on H2, invisible on one arm.
    rival = sp.Matrix([0, h, 0, -(1 - g - h), 0, 0])
    assert (matrix(h) * rival).expand() == sp.zeros(3, 1)
    assert sp.expand((matrix(k) * rival)[1]) == sp.expand((h - k) * (1 - g))
    early = s.early
    start = [0, -2, 2]
    np.testing.assert_allclose(
        early.stocks(start, 1), early.stocks(start, 2), atol=2e-14, rtol=0
    )


def test_two_comparisons_and_held_third():
    records = s.report()
    stored = json.loads(s.OUT.read_bytes())
    prior = s.d.a.replay()
    reference = np.array(
        [[0, 0], prior["at_P_2"], [0, 0], [0, 0], prior["at_R_3"]], dtype=float
    )
    for name, run in records["arms"].items():
        assert run["max_error_gain"] < 1572 and run["held_max_error"] < 1e-14
        np.testing.assert_allclose(
            run["measurements"],
            stored["arms"][name]["measurements"],
            rtol=0,
            atol=2e-14,
        )
        np.testing.assert_allclose(
            run["recovered_H8_H2_per_branch"],
            np.tile(reference.T, (3, 1)),
            rtol=0,
            atol=2e-14,
        )
    m = sp.Matrix([prior["at_P_2"], prior["at_R_3"]]) * sp.Matrix([[4, 8], [0, 4]]) / 3
    assert m.det() == -sp.Rational(23, 708588)
    assert m.inv().norm(sp.oo) < 888
    gain = 1572
    assert gain * (5e-7 + 0.096e-6) / (1 - gain * 4e-6) < 0.001 < 67 / 23328 / 2


def test_held_early_c_charge_tally_from_two_late_means():
    # Change C instead of U, with the independently registered exterior.
    chart, reader = s.d.field()
    start = s.early.launch(reader, 0, -1)
    hist = (s.early.stocks(start, 1) + 2 * s.early.stocks(start, 2)) / 3
    observed = hist @ s.handoff(chart)[:, :, -1]
    remote = np.array([observed[:2].sum(), observed[2:].sum()])
    inverse = np.array([[6237 / 46, 13122 / 23], [-2916 / 23, -17496 / 23]])
    np.testing.assert_allclose(inverse @ remote, hist[1:], rtol=0, atol=2e-14)
