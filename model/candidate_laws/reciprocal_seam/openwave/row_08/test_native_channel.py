from fractions import Fraction
from itertools import product

import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_08 import native_channel as experiment


def test_exact_charge_and_load_coincidences_on_both_orientations():
    for source, reference, sign in (((6, 0), (4, 5), 1), ((0, 6), (5, 4), -1)):
        for offset in (-11, 0, Fraction(7, 5)):
            panel = experiment.compare(source, reference, incoming=offset)
            assert panel["input_excess_thirds"] == [-3 * sign, 3 * sign]
            assert panel["restored_reference_probability"] == "1/2"
            assert panel["both_loads_match_probability"] == "1"
            assert panel["input_meter"]["mean"] == "65/2"
            assert panel["output_meter_before_resolving_charges"]["mean"] == "1"
            assert len(panel["histories"]) == 4
            for record in panel["histories"]:
                assert record["probability"] == "1/4"
                assert record["collar"][1] == 2 * sign
                assert record["current_thirds_into_left"] == (
                    3 * sign if tuple(record["output"]) == reference else 0
                )
        sham = experiment.compare(source, reference, enrolled=False)
        assert sham["histories"][0]["collar"] is None
        assert sham["restored_reference_probability"] == "0"


def test_charge_and_coin_copies_on_the_full_signed_column():
    # Literal weak-order by coin basis, with the corresponding signed current
    # fixed by the endpoint charges. The terminal projector compares to the
    # original sharp input on the image of its isometric write.
    ket = sp.Matrix([1, 1, -1, -1]) / 2
    projector = ket * ket.T
    swap = sp.Matrix([[int(j == (i + 2) % 4) for j in range(4)] for i in range(4)])
    odd = (sp.eye(4) - swap) / 2
    z = sp.Symbol("z")
    assert (sp.eye(4) + (z - 1) * odd) * ket == z * ket
    predictions = experiment.continuation((6, 0), (4, 5))
    for name, copy in (
        ("no_read", lambda i: 0),
        ("charge_copy", lambda i: i // 2),
        ("collar_coin_copy", lambda i: i % 2),
        ("charge_and_coin_copies", lambda i: i),
    ):
        reduced = sp.Matrix(4, 4, lambda i, j: projector[i, j] if copy(i) == copy(j) else 0)
        exact = (reduced * projector).trace()
        assert str(exact) == predictions["ideal_full_inverse_input_return_probability"][name]
    assert predictions["feedback_terminal_stocks"] == [4, 5]
    assert predictions["feedback_terminal_current_thirds"] == 3


def test_independent_forward_truth_table_and_contact_costs():
    # Derive support solely from the coarse contrast guard and the opposite
    # weak signs of a strict output, independently of the signed-word replay.
    charges = (0, 1, 1, 1, 0, -3, -3)
    labels = range(7)
    accepted = []
    for a, b, x, y in product(labels, repeat=4):
        if {charges[a] - charges[x], charges[b] - charges[y]} != {-3, 3}:
            continue
        outputs = {(4, 5), (5, 4)} if {a, b} == {0, 6} else {(a, b)}
        if (x, y) in outputs:
            accepted.append({"input": [a, b], "reference": [x, y], "probability": "1/2"})
    assert experiment.classify()["opposite_unit_sources_with_nonzero_restoration"] == accepted
    data = experiment.report()
    assert data["pair_input_energy_minus_two_singles_plus_reference"] == "16"
    assert data["absolute_colour_singlet_and_lower_on_vacancy"]["strict_terms_consuming_one_double"] == 8
    assert [data["arms"][arm]["histories"][0]["collar"] for arm in
            ("reference", "negative_only", "positive_only")] == [None] * 3


def test_weak_hole_conjugacy_including_a_coherent_quiet_reference():
    # The particle-hole complement is bitwise complement on the two weak
    # occupation bits. Each weak label represents one Fock occupation.
    occupation = {0: (0, 0), 4: (1, 0), 5: (0, 1), 6: (1, 1)}
    by_occupation = {bits: s for s, bits in occupation.items()}
    for stock, (upper, lower) in occupation.items():
        hole = by_occupation[1 - upper, 1 - lower]
        assert experiment.HOLES[stock] == hole
        assert experiment.CHARGE_THIRDS[stock] == -3 * lower
        assert experiment.LOADS[stock] == upper + lower
    # The two collared exchange orderings acquire opposite signs. The quiet
    # component of the coherent source keeps its blank collar.
    strict = sp.Matrix([1, 1, -1, -1]) / 2
    quiet = sp.Matrix([1])
    target = strict.col_join(quiet)
    unsigned = (-strict).col_join(quiet)
    assert target.dot(unsigned) == 0
    result = experiment.weak_conjugacy()
    assert result["strict_quiet_coherent_overlap_without_collar_phase_squared"] == "0"
    assert result["missing_reflected_seven_stock_charges_thirds"] == [-2]
