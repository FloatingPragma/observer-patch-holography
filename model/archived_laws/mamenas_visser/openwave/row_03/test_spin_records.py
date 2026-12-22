import json

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_03 import measure as m
from model.candidate_laws.mamenas_visser.openwave.row_03 import polarized as p


def test_all_ordered_seams_have_the_double_material_ratio_in_both_triplets():
    vectors, _ = law.port_vectors()
    golden = (1 + np.sqrt(5)) / 2

    def integral_coefficients(coordinate):
        if abs(coordinate) == golden:
            return (0, int(np.sign(coordinate)))
        assert coordinate in (-1, 0, 1)
        return (int(coordinate), 0)

    for a, b in law.LABELLING:
        integer, golden_part = 0, 0
        for x, y in zip(vectors[a], vectors[b], strict=True):
            xa, xb = integral_coefficients(x)
            ya, yb = integral_coefficients(y)
            alpha, beta = xa - ya, xb - yb
            # Square in Z[phi] with phi^2 = 1 + phi.
            integer += alpha**2 + beta**2
            golden_part += 2 * alpha * beta + beta**2
        assert (integer, golden_part) == (4, 0)
        for edge in ((a, b), (b, a)):
            for sector in (0, 1):
                block = slice(3 * sector, 3 * sector + 3)
                angles = []
                for phi in (2/3, 4/3):
                    rotation = law.seam_kraus(edge, np.sqrt(phi))[sector][block, block]
                    angles.append(m.angle_of(rotation.real))
                np.testing.assert_allclose(angles[1] / angles[0], 4 / np.sqrt(7), atol=1e-12, rtol=0)


def test_ternary_and_refusal_records_and_moving_control():
    data = json.loads(m.RECORD.read_text())
    for lab in data["labs"]:
        assert lab["fair_direction"]["swap_plus"] == lab["uniform"]["swap_plus"]
        for arm in ("uniform", "sharp", "fair_direction", "matched"):
            for row in lab[arm]["terminal"].values():
                counts = np.asarray(row["joint_counts"]).reshape(3, 3, 3, 4)
                assert np.all(counts[:, :, :, 3] == 0)
                assert np.all(counts.sum(axis=(2, 3)) == m.READ_SHOTS)
                assert np.all(counts[:, :, :, :3].sum(axis=2) > 0)
                eps, _, _ = m.shot_bounds()
                np.testing.assert_allclose(m.recorded_matrix(row), row["computed_spin_matrix"], atol=eps, rtol=0)
    assert len(m.verify_science(data)) == 2


def test_gate_rejects_erasing_the_matched_outcomes_without_discarding_trials():
    data = json.loads(m.RECORD.read_text())
    lab = data["labs"][0]
    lab["uniform"]["terminal"]["1"] = lab["uniform"]["uncorrelated_terminal"]["1"]
    with pytest.raises(ValueError, match="directed-turn"):
        m.verify_science(data)


def test_gate_rejects_a_cost_that_no_longer_separates_the_alternatives():
    data = json.loads(m.RECORD.read_text())
    lab = data["labs"][1]
    base = lab["formation"]["uniform"]
    sharp = lab["formation"]["sharp"]
    for old, new in zip(base, sharp, strict=True):
        for i in range(3):
            new["inserted"][i] = round((old["inserted"][i] + new["inserted"][i]) / 2)
    with pytest.raises(ValueError, match="mismatch rejection"):
        m.verify_science(data)


def test_aligned_spin_is_stationary_at_ideal_contrast_on_each_service():
    source = p.launches()["stationary_axis"]
    native = law.seam_kraus(m.EDGE, np.sqrt(4 / 3))
    out = law.channel(native, source)
    np.testing.assert_allclose(out, source, atol=1e-12, rtol=0)
    np.testing.assert_allclose(law.channel(native, m.TAU), m.TAU, atol=1e-12, rtol=0)
    for direction in ("x", "y", "z"):
        x = p.launches()[direction]
        assert np.linalg.norm(law.channel(native, x) - x) > .05


def test_polarized_spins_reverse_with_the_law_and_direct_counts_resolve_them():
    labs = json.loads(p.FILE.read_text())["labs"]
    assert all(row["native_inverse_directed_cosine"] < -.999 for row in p.check(labs))
    labs[0]["terminal"]["1"]["inverse"] = labs[0]["terminal"]["1"]["native"]
    with pytest.raises(ValueError, match="direct periodic"):
        p.check(labs)
