import json
import numpy as np

from model.experiments.mamenas_visser_family_measurements.particle_properties.leptons import (
    __main__ as s,
)


def test_heralded_and_neutral_sources_are_orthonormal():
    stocks, p = s.source_preparations()
    for group in ("cyclic", "neutral"):
        basis = np.column_stack([v for k, v in stocks.items() if k.startswith(group)])
        np.testing.assert_allclose(basis.conj().T @ basis, np.eye(3), atol=1e-13)
    assert abs(sum(p) - 1) < 1e-14
    assert np.argmax(p) != np.argmin(p)


def test_properties_recomputed_from_projections_and_counts():
    stored = json.loads((s.HERE / "results.json").read_text())
    stocks, _ = s.source_preparations()
    for lab in stored["labs"]:
        for k, arms in lab["rows"].items():
            for name, row in arms.items():
                v = stocks[k] if name == "prepared" else stocks[k].conj()
                assert (
                    row["charge_in_reference_units"][1]
                    < 0
                    < row["charge_in_reference_units"][2]
                )
                assert row["canonical_closed_spatial_loop"]["signed_X"][1] > 0.994
                colour = row["supplied_first_sector_colour_pulses"]
                assert max(r["rate"][1] for r in colour.values()) > 0.628
                for gen, sub in colour.items():
                    U = s.expm(-1j * np.pi / 2 * s.pair_modes()[gen].reshape(3, 3))
                    exact = 1 - abs(np.vdot(v, U @ v)) ** 2
                    assert (
                        sub["rate"][1] <= exact + 1e-13
                        and exact <= sub["rate"][2] + 1e-13
                    )
                assert row["mean_weak_singlet_candidate_leakage"][1] > 0.30


def test_atlas_fields_and_complete_inventory():
    data = json.loads((s.HERE / "atlas.json").read_text())
    assert set(data) == {"e", "mu", "tau", "nu-e", "nu-mu", "nu-tau"}
    assert all(
        set(row) == {"charge", "spin", "colour", "mass", "remaining"}
        and all(isinstance(v, str) and v for v in row.values())
        for row in data.values()
    )
