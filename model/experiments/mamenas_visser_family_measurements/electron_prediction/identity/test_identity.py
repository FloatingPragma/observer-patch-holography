import hashlib
import json

import numpy as np

from model.experiments.mamenas_visser_family_measurements.electron_prediction.identity import (
    __main__ as study,
)


def test_source_keys_and_enrollments_match_without_mass_input(monkeypatch):
    monkeypatch.setattr(study.source, "ANCHOR_MEV", float("nan"))
    raw, tape, word, ports, bookings = study.archive_inputs()
    assert ports == [1, 2, 4, 10]
    original = json.loads((study.source.HERE / "results.json").read_bytes())
    assert original["source_sha256"] == hashlib.sha256(raw).hexdigest()
    assert original["ports"] == ports
    result = json.loads((study.HERE / "results.json").read_text())
    for rows in (lab["rows"] for lab in result["labs"]):
        for r in rows:
            p, n = r["port"], r["mesh"]
            assert bookings[n] == original["bookings"][str(n)]["contrast"]
            basis, weights, fired = study.checked_source(tape, word, p, bookings[n])
            np.testing.assert_allclose(basis.conj().T @ basis, np.eye(3), atol=1e-13)
            archived = next(item for item in original["runs"] if item["mesh"] == n)[
                "labs"
            ][0]["ports"][str(p)]
            assert fired == archived["active_edges"] == r["fired_word"]
            assert abs(archived["selection"]["enrolled_fraction"] - weights[0]) < 1e-4
            np.testing.assert_allclose(
                np.asarray(r["enrollment_counts"]) / study.SHOTS,
                weights,
                atol=study.ERR_RATE,
            )
            assert word[p] != word[r["neighbor_contact"]["neighbour"]]
            for herald, weight in zip(
                r["source_enrollments_all_terminal_settings"], weights, strict=True
            ):
                assert herald["accepted"] == 42 * study.SHOTS
                kept = herald["accepted"] / (herald["accepted"] + herald["refused"])
                assert abs(kept - weight) < 0.0005


def test_vector_and_spinor_loops_have_distinct_phase_invariant():
    _, tape, word, ports, b = study.archive_inputs()
    group = study.actions()
    for p in ports:
        basis, *_ = study.checked_source(tape, word, p, b[64])
        outs = study.spatial_controls(p, word[p], group, basis)
        for k, arms in outs.items():
            spinor = basis.conj().T @ arms["geometric_spinor"] @ basis
            sign = 1 if k == "turn_4pi" else -1
            np.testing.assert_allclose(spinor, np.diag([sign, 1, sign]), atol=2e-14)
            np.testing.assert_allclose(arms["canonical_vector"], np.eye(3), atol=2e-14)
            # A scalar phase on the fivefold generator drops out of a true group commutator.
            scalar_sign = -1 if k == "turn_2pi" else 1
            np.testing.assert_allclose(
                arms["scalar_phase"], scalar_sign * np.eye(3), atol=2e-14
            )


def test_count_only_receiver_decisions_and_control_scope():
    j = json.loads((study.HERE / "results.json").read_text())
    for lab in j["labs"]:
        for r in lab["rows"]:
            w = r["neighbor_contact"]
            assert not study.passes_charge(w["charge"]["product"])
            assert study.passes_charge(w["charge"]["source_coupled"])
            assert not study.passes_weak(w["weak"]["product"])
            assert study.passes_weak(w["weak"]["source_coupled"])
            for i, k in enumerate(study.CHARGES):
                for arm, q in (("product", 0), ("source_coupled", k)):
                    _, lo, hi = w["charge"][arm][i]["response_in_reference_units"]
                    assert lo < q < hi
                assert not study.passes_spin(r["spatial_controls"], "scalar_phase")
                assert study.passes_spin(r["spatial_controls"], "geometric_spinor")
                assert all(
                    row["returned"][i]["changed"] == 0
                    for row in r["colour_pulses"].values()
                )
                assert (
                    max(
                        row["first_sector_reference"][i]["change_interval"][1]
                        for row in r["colour_pulses"].values()
                    )
                    > 0.60
                )
            assert r["gates"]["native_coherent_spatial_loop"] == "unavailable"
            assert r["gates"]["native_candidate"] is False


def test_charge_fit_starts_at_raw_pointer_counts():
    j = json.loads((study.HERE / "results.json").read_text())

    def phase(banks):
        angles = []
        for bank in banks:
            x, y = 2 * np.asarray(bank["positive_xy"]) / study.SHOTS - 1
            angles.append(np.arctan2(y, x))
        return (angles[1] - angles[0]) / 2

    assert j["scalar_interval_count_upper_bound"] <= j["max_scalar_intervals"]
    for lab in j["labs"]:
        for row in lab["rows"]:
            data = row["neighbor_contact"]
            reference = phase(data["reference_standards"]["1"]["banks"])
            for arm in data["charge"].values():
                for source in arm:
                    point = phase(source["banks"]) / reference
                    assert abs(point - source["response_in_reference_units"][0]) < 1e-13
