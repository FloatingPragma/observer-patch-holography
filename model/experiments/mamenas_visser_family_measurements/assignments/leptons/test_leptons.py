import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_family_measurements.assignments.leptons import (
    __main__ as s,
)


def test_archived_product_service_and_matched_exchange():
    for sector in (0, 1):
        src, dst = np.eye(6)[[3 * sector + 1, 3 * (1 - sector) + 2]]
        initial = np.kron(src, dst)
        joint = np.outer(initial, initial)
        for edge in s.EDGES:
            ks = s.law.seam_kraus(edge, np.sqrt(2))
            for exchange in (0, 1):
                actual = s.law.marginals(s.law.exchange_control(ks, joint, exchange))
                p = [s.law.probability(r, s.law.SECTORS[sector]) for r in actual]
                np.testing.assert_allclose(p, [1 - exchange, exchange], atol=1e-14)
                assert s.sector_at_cut(edge, sector, exchange) == exchange


def test_charge_dilation_and_all_plane_bound():
    rng = np.random.default_rng(230178)
    for sector in (0, 1):
        charges = np.array([0, -1, -1]) * (1 - 2 * sector)
        conserved = np.exp(2j * np.pi * (charges[:, None] + np.arange(5)) / 5).ravel()
        native = [s.native_turn(e, sector) for e in s.EDGES]
        bound = s.obstruction(native)
        assert bound > (0.125 if sector == 0 else 0.022)
        for offset in range(20):
            v = rng.normal(size=3) + 1j * rng.normal(size=3)
            v /= np.linalg.norm(v)
            misses = [1 - abs(np.vdot(v, u @ v)) ** 2 for u in native]
            assert np.mean(misses) >= bound - 1e-13
        for r in native:
            lift = s.compare_lift(r)
            D = s.current_pointer(lift, sector)
            np.testing.assert_allclose(D.conj().T @ D, np.eye(15), atol=1e-14)
            np.testing.assert_allclose(
                conserved[:, None] * D, D * conserved[None, :], atol=1e-14
            )
            np.testing.assert_allclose(lift[:, 2], [0, 0, 1], atol=1e-14)
            for i, j in np.ndindex(3, 3):
                p = s.joint_probabilities(
                    lift, sector, i, j, s.tag_basis(), pointer=True
                )
                np.testing.assert_allclose(
                    p.sum(axis=(1, 2)), abs(lift[:, i]) ** 2, atol=1e-14
                )


def test_raw_reader_weak_graph_and_mirror_controls():
    record = json.loads((s.HERE / "results.json").read_text())
    assert record["primary_bounds"] <= record["max_primary_bounds"]
    for lab in record["labs"]:
        assert s.compact(s.read(lab["raw"])) == lab["reads"]
        for sec in ("0", "1"):
            native = lab["reads"][sec + "_native"]
            lift = lab["reads"][sec + "_lift_exchange"]
            assert native["active_source_detected_at_far"][0] == 0
            assert native["singlet_leakage"][1] > 0.065
            assert lift["active_source_detected_at_far"][0] == 1
            assert lift["singlet_leakage"][0] == 0
            assert lift["far_wrong_pointer_given_conversion"][0] == 0
            assert (
                lab["reads"][sec + "_native_exchange"][
                    "far_wrong_pointer_given_conversion"
                ][0]
                == 1
            )
            assert (
                lift["rotation_strength_in_enrolled_angle_units"][1]
                < 1
                < lift["rotation_strength_in_enrolled_angle_units"][2]
            )
            for i, row in enumerate(
                lift["far_converted_neutral_family_to_charged_intervals"]
            ):
                for j, (_, lo, hi) in enumerate(row):
                    assert 0 < lo < abs(s.tag_basis()[i, j]) ** 2 < hi
            unmixed = lab["reads"][sec + "_lift_exchange_unmixed"]
            points = [
                [cell[0] for cell in row]
                for row in unmixed["far_converted_neutral_family_to_charged_intervals"]
            ]
            np.testing.assert_equal(points, np.eye(3))
            spin = lab["spin"][sec]
            assert (
                spin["spin_blind_equal_mixture_selected_vs_mirror_max_difference"]
                < 1e-14
            )
            for arm in (
                "selected",
                "mirror",
                "spin_independent_lift",
                "vector_exchange",
            ):
                _, lo, hi = spin["reads"][arm][
                    "conversion_at_negative_minus_positive_helicity"
                ]
                if arm in ("selected", "mirror"):
                    assert lo * hi > 0
                else:
                    assert lo < 0 < hi


def test_atlas_source_contract():
    root = s.HERE.parents[4]
    atlas = json.loads((s.HERE / "atlas.json").read_text())
    assert set(atlas) == {"e", "mu", "tau", "nu-e", "nu-mu", "nu-tau"}
    for row in atlas.values():
        assert set(row) == {
            "observable",
            "premise",
            "consequence",
            "scope",
            "remaining",
            "theorems",
        }
        assert all(
            isinstance(row[k], str) and row[k].strip() for k in row if k != "theorems"
        )
        assert all((root / Path(path)).is_file() for path in row["theorems"])
