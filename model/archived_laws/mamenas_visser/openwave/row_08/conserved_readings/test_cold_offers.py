import numpy as np
import pytest
import sympy as sp

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_08.conserved_readings.cold_offers import run


@pytest.fixture(scope="module")
def experiment():
    return run()


def test_source_and_reversed_antipode_are_the_two_cold_preserving_offers(experiment):
    rows = {tuple(r["edge"]): r for r in experiment["offers_for_either_enrollment"]}
    assert len(rows) == 60
    cold = {edge for edge, row in rows.items() if sum(row["positive_probability_by_sign"]) < 1e-12}
    assert cold == {(0, 1), (2, 3)}
    for edge in ((1, 0), (3, 2)):
        assert sum(rows[edge]["orbital_gain_by_sign"]) > .1
    np.testing.assert_allclose(rows[(0, 5)]["positive_probability_by_sign"],
                               [0, .11808329], atol=5e-9, rtol=0)
    np.testing.assert_allclose(rows[(0, 5)]["orbital_gain_by_sign"],
                               [0, .10119966], atol=5e-9, rtol=0)


def test_exact_clear_rotation_axes_separate_all_58_exciting_offers(experiment):
    # At full contrast the real spin-one rotation has axis proportional to
    # sqrt(2)(a+b) + a×b and angle pi*|axis|/20. At angle in (0,pi)
    # its two circular eigenrays determine its axis up to orientation.
    golden = (1 + sp.sqrt(5)) / 2
    palette = {float(v): v for v in (0, 1, -1, golden, -golden)}
    vectors = [sp.Matrix([palette[x] for x in xyz]) for xyz in law.port_vectors()[0]]

    def axis(edge):
        a, b = (vectors[i] for i in edge)
        return sp.sqrt(2) * (a + b) + a.cross(b)

    source_axis = axis(experiment["summary"]["source_clock_seam"])
    aligned = []
    for row in experiment["offers_for_either_enrollment"]:
        vector = axis(row["edge"])
        assert sp.expand(vector.dot(vector)) == 18 + 6 * sp.sqrt(5)
        if all(sp.expand(entry) == 0 for entry in source_axis.cross(vector)):
            aligned.append(row["edge"])
    assert aligned == [[0, 1], [2, 3]]


def test_bank_keeps_all_terminal_levels_and_accounts_for_each_positive_reading(experiment):
    levels = np.asarray(experiment["summary"]["sector_relative_levels"])
    for row in experiment["offers_for_either_enrollment"]:
        banks = np.asarray(row["native_sign_left_level_right_level"])
        assert banks.shape == (2, 6, 6)
        assert np.min(banks) >= 0
        np.testing.assert_allclose(banks.sum(axis=(1, 2)), [.5, .5], atol=1e-12, rtol=0)
        # Independently sum the actual two addressed dials by explicit outcome.
        for sign, bank in enumerate(banks):
            tally = sum(bank[i, j] * (levels[i] + levels[j]) for i, j in np.ndindex(6, 6))
            click = sum(bank[i, j] for i, j in np.ndindex(6, 6) if i % 3 or j % 3)
            assert abs(tally - row["orbital_gain_by_sign"][sign]) < 1e-12
            assert abs(click - row["positive_probability_by_sign"][sign]) < 1e-12
            assert tally + 1e-12 >= click * levels[4]


def test_distinct_preparations_and_no_turn_retain_the_charge_witness(experiment):
    idle = np.asarray(experiment["uncoupled_left_level_right_level_by_enrollment"])
    np.testing.assert_allclose(idle[:, 0, 3], [1, 0], atol=1e-12, rtol=0)
    np.testing.assert_allclose(idle[:, 3, 0], [0, 1], atol=1e-12, rtol=0)
    before_turn = np.asarray(experiment["turn_off_sign_left_level_right_level_both_enrollments_all_edges"])
    expected = np.zeros_like(before_turn)
    expected[:, 0, 3] = expected[:, 3, 0] = .25
    np.testing.assert_array_equal(before_turn, expected)
