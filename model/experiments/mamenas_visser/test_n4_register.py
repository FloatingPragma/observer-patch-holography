import numpy as np
import pytest
from scipy.linalg import block_diag
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser.candidate import (
    PORT_DIMENSION as DIM,
)
from model.candidate_laws.mamenas_visser.candidate import (
    SECTORS, THETA, channel, exchange_control, generators, kraus, lueders,
    marginals, mismatch, pair_kraus, port_vectors, probability, seam_kraus,
    seam_terms, seam_unitary,
)
from model.evaluation.evaluate import carrier_checks
from model.executable_model import CELL_SEAMS, laws

from .__main__ import run


@pytest.fixture(scope="module")
def records():
    return run()


def test_seam_exponential_has_the_declared_signs_in_both_triplets():
    vectors, conjugate = port_vectors()
    for a, b in CELL_SEAMS:
        for s in (0., 0.31, np.sqrt(2)):
            expected = []
            for points in (vectors, conjugate):
                left, right = points[[a, b]]
                turn = -THETA * (s * (left + right) / 4 + s**2 * np.cross(left, right) / 8)
                expected.append(Rotation.from_rotvec(turn).as_matrix())
            actual = sum(seam_kraus((a, b), s))
            assert np.allclose(actual, block_diag(*expected), rtol=0, atol=1e-14)


def test_frozen_channels_are_cptp_on_all_seams(records):
    assert records["carrier"] == {"ports": 12, "seams": 30, "faces": 20}
    audit = records["frozen_channel"]
    assert audit["cases"] == 600
    assert audit["max_unitary_entry_error"] < 1e-13
    assert audit["max_kraus_completeness_entry_error"] < 1e-13
    assert audit["minimum_choi_eigenvalue"] > -1e-13


def test_registered_candidate_exposes_complete_seams_without_a_generator(monkeypatch):
    from model.candidate_laws.n4_register import candidate as original

    candidate = laws.load("mamenas_visser")
    assert original is candidate is laws.load("n4_register")
    assert candidate.NAME == "n4_register"  # Stored in the original Row 4 receipt.
    assert "mamenas_visser" in laws.names() and "n4_register" not in laws.names()
    assert candidate.ROLE == "experimental"
    checks = carrier_checks(candidate)
    assert checks["native_cell"]["status"] == checks["seam_cptp"]["status"] == "pass"
    assert "rank_three_response" not in checks
    registered = candidate.seam_kraus
    monkeypatch.setattr(candidate, "seam_kraus", lambda edge, s: registered(edge, s)[:-1])
    assert carrier_checks(candidate)["seam_cptp"]["status"] == "fail"


def test_registered_seam_preserves_a_disjoint_entangled_reference():
    rng = np.random.default_rng(371)
    ket = rng.normal(size=(DIM**2, 2)) + 1j * rng.normal(size=(DIM**2, 2))
    ket /= np.linalg.norm(ket)
    state = np.outer(ket.ravel(), ket.ravel().conj())
    operators = pair_kraus(seam_kraus((0, 1), 0.81))
    output = channel((np.kron(operator, np.eye(2)) for operator in operators), state)
    before = np.trace(state.reshape(DIM**2, 2, DIM**2, 2), axis1=0, axis2=2)
    after = np.trace(output.reshape(DIM**2, 2, DIM**2, 2), axis1=0, axis2=2)
    assert abs(before[0, 1]) > 1e-3
    np.testing.assert_allclose(after, before, atol=1e-14, rtol=0)


def test_swap_counts_predict_the_held_commutator_record(records):
    turn = records["commutator_click"]
    lo, hi = turn["source"]["phi_interval"]
    assert lo < turn["exact_phi"] < hi
    predicted = turn["from_measured_contrast"]["born_probability"]
    held_rate = turn["held_full"]["yes"] / records["shots_per_cohort"]
    assert abs(held_rate - predicted) <= (
        turn["born_prediction_radius_from_source"] + turn["held_click_sampling_radius"]
    )
    assert turn["held_full"]["born_probability"] < 0.35
    assert turn["held_reversed"]["born_probability"] > 0.65
    assert turn["held_no_commutator"]["born_probability"] == pytest.approx(0.5, abs=1e-14)


def test_hilbert_schmidt_contrast_is_a_three_cohort_swap_record():
    rng = np.random.default_rng(17)
    densities = []
    for _ in range(2):
        matrix = rng.normal(size=(DIM, DIM)) + 1j * rng.normal(size=(DIM, DIM))
        density = matrix @ matrix.conj().T
        densities.append(density / np.trace(density))
    left, right = densities
    swap = np.eye(DIM**2)[np.arange(DIM**2).reshape(DIM, DIM).T.ravel()]
    plus = (np.eye(DIM**2) + swap) / 2
    aa, bb, ab = (2 * probability(np.kron(a, b), plus) - 1
                  for a, b in ((left, left), (right, right), (left, right)))
    assert aa + bb - 2 * ab == pytest.approx(mismatch(left, right), abs=1e-14)


def test_oriented_seam_covariance_and_the_reverse_echo(records):
    geometry = records["geometry"]
    assert geometry["proper_rotations"] == 60
    assert geometry["rotated_seam_tests"] == 1800
    assert geometry["rotated_seams_with_reversed_order"] == 900
    assert geometry["max_directed_click_error"] < 1e-13
    assert geometry["max_sorted_label_click_shift"] > 0.32
    assert len(geometry["face_return_probabilities"]) == 20
    assert all(abs(face["forward"] - face["no_commutator"]) > 0.025
               for face in geometry["face_return_probabilities"])
    turn = records["commutator_click"]
    assert turn["forward_then_reverse_return"]["born_probability"] < 0.46
    assert turn["forward_then_inverse_return"]["born_probability"] == pytest.approx(1)


def test_recomputing_contrast_breaks_mixture_consistency(records):
    mixture = records["mixture"]
    assert mixture["recomputed_at_half_mix"]["born_probability"] > mixture["pooled_endpoint_probability"] + 0.009
    assert mixture["recorded_probability_shift_95pct_interval"][0] > 0
    assert mixture["frozen_at_half_mix"]["born_probability"] == pytest.approx(
        mixture["frozen_pooled_endpoint_probability"], abs=1e-14
    )


def test_unobserved_step_preserves_the_observed_disagreement(records):
    repair = records["repair"]
    opposite = repair["opposite_sectors"]
    assert opposite["exact_phi"] == pytest.approx([2 / 3, 2 / 3, 1 / 6], abs=1e-14)
    assert repair["within_first_sector_exact_phi"] == pytest.approx([2., 2.], abs=1e-14)
    assert repair["cell_mean_phi_after_each_sweep"] == pytest.approx([1 / 9] * 9, abs=1e-14)
    for key, expected in (
        ("paired_sector_records_after", [0., 1., 0., 0.]),
        ("paired_sector_records_after_swap", [0., 0.75, 0.25, 0.]),
    ):
        pair_records = opposite[key]
        assert [record["born_probability"] for record in pair_records] == pytest.approx(expected, abs=1e-14)
        assert all(record["count"] == 0 for record in pair_records if record["left"] == record["right"])


def test_exchange_reduces_marginal_contrast_on_an_entangled_pair():
    rng = np.random.default_rng(19)
    ket = rng.normal(size=DIM**2) + 1j * rng.normal(size=DIM**2)
    ket /= np.linalg.norm(ket)
    joint = np.outer(ket, ket.conj())
    left, right = marginals(joint)
    port_generators = generators(*port_vectors())
    unitary = seam_unitary(seam_terms(*port_generators[:2]), 0.81)
    operators = kraus(unitary)
    pinched_difference = channel(SECTORS, left - right)
    assert np.linalg.norm(pinched_difference) > 0.1
    for weight in (0., 0.25, 0.5, 1.):
        output = exchange_control(operators, joint, weight)
        after_left, after_right = marginals(output)
        expected = (1 - 2 * weight) * unitary @ pinched_difference @ unitary.conj().T
        assert np.allclose(after_left - after_right, expected, atol=1e-14, rtol=0)
        assert np.trace(output) == pytest.approx(1, abs=1e-14)
        assert np.linalg.eigvalsh(output).min() > -1e-14


def test_lueders_conditioning_respects_impossible_and_repeat_reads(records):
    public = records["public_records"]
    assert public["agreed_coherent_input_phi"] == 0
    assert public["phase_return_before"]["born_probability"] == pytest.approx(1, abs=1e-14)
    assert public["phase_return_after"]["born_probability"] == pytest.approx(0.5, abs=1e-14)
    assert public["repeat_agrees_if_first"]["no"] == public["repeat_agrees_if_second"]["no"] == 0
    assert public["impossible_record"] == {"probability": 0., "has_conditional_density": False}

    charge_free = generators(*port_vectors())
    unitary = seam_unitary(seam_terms(*charge_free[:2]), 0.9)
    projector = np.diag([1., 0., 0., 0., 0., 0.])
    input_density = (SECTORS[0] + SECTORS[1]) / DIM
    p, pre = lueders(input_density, projector)
    branch_op = unitary @ projector
    branch = branch_op @ input_density @ branch_op.conj().T
    assert np.allclose(branch / p, unitary @ pre @ unitary.conj().T, atol=1e-14, rtol=0)
    assert probability(branch / p, projector) < 0.9
    assert probability(branch / p, unitary @ projector @ unitary.conj().T) == pytest.approx(1, abs=1e-14)
