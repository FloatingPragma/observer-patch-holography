"""Controls for the exact join and the finite-count rank claim."""
from fractions import Fraction
import json
from math import exp
import sys

import numpy as np
import pytest

from model.experiments.joined_seam.current_epoch import probe_blades

from . import joint_detector as detector
from . import joint_structure as structure


def test_duplicate_and_invertible_input_coordinates():
    # An unobserved third direction survives both duplication and an exact shear.
    panel = structure.matrix([[1, 0], [0, 1], [1, 1]])
    shear = structure.matrix([[1, 0, 0], [0, 1, 0], [30, 0, 1]])
    assert panel.hstack(panel).rank() == 2
    assert (shear * panel).rank() == 2
    assert shear.det() == structure.FIELD.one
    assert np.linalg.norm(structure.decimal_matrix(shear * panel), ord=2) > 30
    error = structure.matrix([[1, 0], [0, 0], [0, 0]])
    scale = np.linalg.norm(structure.decimal_matrix(shear), ord=2)
    assert 1 < np.linalg.norm(structure.decimal_matrix(shear * error), ord=2) <= scale


def test_charge_trace_and_pointer_normalization():
    # A pure weak flip leaves the identity amplitude only on the three colour
    # levels. The untraced interference is 3*(2i)/25 at blade X.
    i, h = structure.I, structure.HALF
    identity = np.eye(5, dtype=object).tolist()
    identity[3][3] = identity[4][4] = 0
    identity[3][4] = identity[4][3] = i
    flip = structure.matrix(identity)
    identity[3][4] = identity[4][3] = -i
    adjoint = structure.matrix(identity)
    blade = structure.constant_matrix(list(probe_blades())[22][1])
    assert structure.held_plus(flip, adjoint, [blade]) == [h]
    assert structure.held_plus(flip, adjoint, [blade], trace_flux=False) == [h + structure.FIELD(6)/25]

    diagonal = structure.matrix([[v if j == k else 0 for k in range(5)]
                                 for j, v in enumerate([i, 1, 1, -i, 1])])
    inverse = structure.matrix([[v if j == k else 0 for k in range(5)]
                                for j, v in enumerate([-i, 1, 1, i, 1])])
    blade = structure.constant_matrix(list(probe_blades())[2][1])
    assert structure.held_plus(diagonal, inverse, [blade]) == [h + structure.FIELD(3)/25]


def test_wrong_chart_transport_fails():
    entries = json.loads((detector.HERE / "gauge/atomic-rechart.json").read_text())["port_maps_and_native_word_witnesses"]
    permutation = entries[15]["map"]
    permutation[0], permutation[1] = permutation[1], permutation[0]
    with pytest.raises(ValueError, match="exact pulse transport"):
        structure.panels([30], entries)


def test_arm_removal_and_cross_arm_controls():
    _, _, _, table, entries = detector.load_release()
    result, calibration, kernels = structure.exact_structure([30, 31], entries, table)
    assert result["ranks"] == {"raw": 10, "corrected": 10, "joint": 12, "chart_30_corrected": 10,
                               "chart_30_joint": 12}
    assert kernels["raw"].vstack(kernels["corrected"]).rank() == 4
    # Identical corrected outputs for the two native orientations. The
    # complement must come from the raw settings with inverse signed words.
    np.testing.assert_array_equal(calibration[:, 24:48], calibration[:, 72:96])
    assert result["maximum_probability_difference"] < 5e-12


def test_complete_receipt_replay_with_rotated_svd(monkeypatch, capsys):
    # Construct another valid SVD of the released corrected chart-30 panel.
    _, _, _, table, _ = detector.load_release()
    p = detector.table_probabilities(table)[30, 1:25, :, 1].copy()
    p[:, 22:] = .5
    corrected = p[::2] - p[1::2]
    weighted = np.zeros((12, 96))
    weighted[:, 24:48] = corrected

    original_svd = np.linalg.svd
    u, singular, vh = original_svd(weighted, full_matrices=False)
    np.testing.assert_allclose(singular[1:3], singular[1], atol=1e-14, rtol=0)
    rotation = np.array([[.6, -.8], [.8, .6]])
    u[:, 1:3] = u[:, 1:3] @ rotation
    vh[1:3] = rotation.T @ vh[1:3]
    np.testing.assert_allclose((u * singular) @ vh, weighted, atol=1e-14, rtol=0)

    receipt = json.loads(detector.RESULT.read_bytes())
    archived = receipt["candidate_projections"]["corrected_single_chart"]["input_basis_integer_numerators"]
    # A sign convention cannot make these columns agree with the receipt.
    assert np.max(np.abs(np.abs(u[:, 1:3]) - np.abs(np.asarray(archived)[:, 1:3]) / detector.DIRECTION_SCALE)) > .01

    def alternate_svd(matrix, *args, **kwargs):
        if kwargs.get("compute_uv", True) and np.array_equal(matrix, weighted):
            return u, singular, vh
        return original_svd(matrix, *args, **kwargs)

    monkeypatch.setattr(np.linalg, "svd", alternate_svd)
    monkeypatch.setattr(sys, "argv", ["joint_detector", "--verify"])
    detector.main()
    assert "rank lower bound 5" in capsys.readouterr().out


def test_finite_sample_full_rank_from_a_rank_one_population():
    # Feasible counts from a population whose only nonzero contrast is .25.
    population = np.array([[.25, 0], [0, 0]])
    plus = np.array([[768, 512], [512, 520]])
    minus = np.full((2, 2), 512)
    sample = (plus - minus).astype(object)
    intervals = [detector.singular_interval(sample, 1024, j) for j in range(2)]
    assert np.linalg.matrix_rank(population) == 1
    assert intervals[-1][0] > 0
    # Four two-sided Hoeffding bounds at .075 imply an operator allowance
    # of .15 through the Frobenius norm. This confidence event excludes rank two.
    assert 8 * exp(-1024 * .075**2) < .05
    assert detector.resolved_rank(intervals, Fraction(3, 20)) == 1


def test_strict_threshold_and_frame_controls():
    quarter = Fraction(1, 4)
    assert detector.resolved_rank([(quarter, quarter)], quarter) == 0
    assert detector.resolved_rank([(quarter, quarter)], quarter - Fraction(1, 10**12)) == 1
    assert detector.resolved_rank([(quarter, quarter)], quarter + Fraction(1, 10**12)) == 0
    one = Fraction(1)
    isotropic = [(one, one)] * 12
    anisotropic = [(one, one)] + [(one/10, one/10)] * 11
    assert detector.frame_allowance(isotropic, 0)["rank_lower"] == 12
    assert detector.frame_allowance(anisotropic, 0)["rank_lower"] == 2
    zero = detector.frame_allowance([(0, 0)] * 12, 0)
    assert zero["rank_lower"] == 0 and zero["anisotropy_upper"] is None
    assert detector.frame_allowance(isotropic, 1)["trace_lower"] == 0


def test_missing_settings_and_zero_response():
    counts = np.zeros((120, 24, 24, 3), dtype="int64")
    with pytest.raises(ValueError, match="Empty"):
        detector.select_charts(counts)
    counts[30, 0, 0] = [8, 3, 3]
    with pytest.raises(ValueError, match="missing"):
        detector.select_charts(counts)
    with pytest.raises(ValueError, match="positive denominators"):
        detector.rates_and_counts(counts, [30])
    counts[30, :, :] = [8, 3, 5]
    assert detector.select_charts(counts) == [30]
    rates, _ = detector.rates_and_counts(counts, [30])
    assert not np.any(rates)


@pytest.mark.parametrize("damage", ["negative", "excess", "float", "shape"])
def test_malformed_counts(damage):
    counts = np.zeros((120, 24, 24, 3), dtype="int64")
    if damage == "negative":
        counts[0, 0, 0, 0] = -1
    elif damage == "excess":
        counts[0, 0, 0, 1] = 1
    elif damage == "float":
        counts = counts.astype(float)
    else:
        counts = counts[..., :2]
    with pytest.raises(ValueError, match="Malformed"):
        detector.select_charts(counts)


@pytest.mark.parametrize("path", [
    detector.BASES, detector.HERE / "row_schema.json", detector.RUN / "signed-detector-counts.npz",
    detector.RUN / "signed-detector-summary.json",
])
def test_release_hash_drift(path):
    data = path.read_bytes()
    assert detector.checked(path.name, data) == data
    with pytest.raises(ValueError, match="SHA-256"):
        detector.checked(path.name, data + b"\x00")
