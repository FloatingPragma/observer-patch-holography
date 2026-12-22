import gzip
import hashlib
import json

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from . import instrument as m
from .__main__ import HERE


def records():
    return json.loads((HERE / "results.json").read_bytes())


def test_cartesian_spin_tomography_reads_real_rotation():
    R = law.seam_kraus((0, 1), 0.91)[1][3:, 3:]
    reconstructed = np.empty((3, 3))
    for k, source in enumerate(m.SPIN_BASES):
        out = R @ source[:, -1]
        for j, detector in enumerate(m.SPIN_BASES):
            p = abs(detector.conj().T @ out) ** 2
            assert abs(p.sum() - 1) < 2e-14
            reconstructed[j, k] = p[2] - p[0]
    np.testing.assert_allclose(reconstructed, R, atol=2e-14)
    np.testing.assert_allclose(R.imag, 0, atol=2e-14)


def test_six_dimensional_native_endpoint_and_real_reference_conjugacy():
    word = law.seam_kraus((0, 5), 1.1)[1][3:, 3:] @ law.seam_kraus((0, 1), 0.8)[1][3:, 3:]
    axis = np.array([2., -1., 3.]) / np.sqrt(14)
    plus, minus = m.circular(axis)
    bases = [axis, plus, minus]
    ops = law.seam_kraus((0, 1), np.sqrt(2))
    swap = np.eye(36).reshape(6, 6, 6, 6).transpose(1, 0, 2, 3).reshape(36, 36)
    measured = []
    for host in bases:
        h = np.r_[np.zeros(3), host]
        rho = np.outer(h, h.conj())
        dark = np.eye(6) - rho
        pair_out = law.channel(law.pair_kraus(ops), np.kron(rho, rho))
        p_dark = np.trace(pair_out @ np.kron(np.eye(6), dark)).real
        theoretical = 1 - abs(np.vdot(h, ops[1] @ h)) ** 2
        np.testing.assert_allclose(p_dark, theoretical, atol=1e-12)
        row = []
        for source in (plus, minus):
            v = np.r_[np.zeros(3), np.linalg.matrix_power(word, 3) @ source]
            pair = np.kron(v, h)
            p_minus = np.vdot(pair, (np.eye(36) - swap) @ pair / 2).real
            np.testing.assert_allclose(p_minus, (1 - abs(np.vdot(h, v)) ** 2) / 2, atol=1e-14)
            row.append(p_minus * p_dark)
        measured.append(row)
    np.testing.assert_allclose(measured[0][0], measured[0][1], atol=1e-14)
    np.testing.assert_allclose(measured[1], measured[2][::-1], atol=1e-14)


def test_temporal_eraser_counts_and_independent_current_forecast():
    weak = json.loads((HERE.parent / "results.json").read_bytes())
    poles, strength = m.spectrum(*weak["material_rates"])
    j = records()
    common = np.ones(m.T) / np.sqrt(m.T)
    for clock in (poles[1], poles[1] + 2 * np.pi / m.T):
        transmitted = np.vdot(common * np.exp(-1j * clock * m.STOPS),
                              common * np.exp(-1j * poles[1] * m.STOPS))
        expected = strength[1, 0] * strength[1, 1] * abs(transmitted) ** 2 / 2
        assert (expected > 0.00056) if clock == poles[1] else (expected < 1e-24)
    for idx, lab in enumerate(j["chart"]):
        on = lab["weak"]["Z"]["neutral"]
        left, right = on["absorption_by_source"][1:]
        assert left[1] > right[2] > 0
        earlier = j["weak_asymmetry_forecast_by_prior_station"][idx]
        assert earlier[0] < on["left_right"][1] < on["left_right"][2] < earlier[1]
        old = lab["ordinary"]["Z"]["neutral"]
        assert old["left_right"][1] <= 0 <= old["left_right"][2]
        assert lab["mirror"]["Z"]["neutral"]["left_right"][2] < -0.18
        assert lab["photon_alone"]["zero"]["neutral"]["absorption_by_source"][1][0] == 0
        # Matching unpolarized incident rates is exact for this distinct oscillator.
        for k in (1, 2):
            assert abs(old["absorption_by_source"][k][0] - (left[0] + right[0]) / 2) < 1e-6


def test_both_stations_preserve_complete_records_and_resolve_booking_alias():
    j = records()
    raw = gzip.decompress((HERE / "counts.json.gz").read_bytes())
    assert hashlib.sha256(raw).hexdigest() == j["counts_sha256"]
    bank = json.loads(raw)
    rows = bank["survey_address_level_cell_port_and_station_axis_counts"]
    assert len(rows) == len({tuple(row[0]) for row in rows}) == 1920
    for _, measurements in rows:
        assert np.all(np.sum(measurements, axis=-1) == m.SHOTS)
    for level, s in j["survey"].items():
        assert s["screened"] == 960 and s["two_lab_box_overlap_with_Z"] == 0
        for h, observed in zip(bank["held"][level], s["time_series"], strict=True):
            for setting in m.SETTINGS:
                counts = np.asarray(h["receivers"][setting]["joint"])
                assert counts.shape == (2, 64, 5)
                assert np.all(counts.sum(axis=-1) == m.SHOTS)
                assert counts[:, :, 4].sum() == 0
                assert observed[setting]["clamp_predictions_overlap"] == 128
            even = observed["real"]
            assert -0.00113 < even["integrated_asymmetry"][1] < 0 < even["integrated_asymmetry"][2] < 0.00113
            centre, lower, upper = even["fourier_centre_lower_upper"][0]
            assert centre[1] > 15 * max(lower[2], upper[2])
            assert observed["circular_plus"]["integrated_asymmetry"][2] < -0.38
            assert observed["circular_minus"]["integrated_asymmetry"][1] > 0.38
    for lab in bank["chart"]:
        for arm in lab.values():
            for setting in arm.values():
                for rows in setting.values():
                    assert np.all(np.sum(rows, axis=-1) == m.CHART_SHOTS)
                    assert np.sum(np.asarray(rows)[:, 4]) == 0


def test_same_total_sector_discriminates_receiver_and_resonance():
    from . import sector

    result = json.loads((HERE / "sector_results.json").read_bytes())
    raw = gzip.decompress((HERE / "sector_counts.json.gz").read_bytes())
    assert hashlib.sha256(raw).hexdigest() == result["counts_sha256"]
    banks = json.loads(raw)
    for level, row in result["levels"].items():
        for receipt, raw in zip(row["labs"], banks["levels"][level], strict=True):
            counts = np.asarray(raw["joint"])
            clamps = np.asarray(raw["clamps"])
            assert counts.shape == (2, 2, 64, 3, 5)
            assert clamps.shape == (2, 3, 2, 3)
            assert (counts.sum(axis=-1) == m.SHOTS).all()
            assert (clamps.sum(axis=-1) == m.SHOTS).all()
            assert raw["local_spectator_marks_L_R"] == [[0, 1], [1, 0]]
            assert counts[..., 4].sum() == clamps[..., 2].sum() == 0
            for endpoint in (row["port"], row["receiver"]):
                assert tuple(sorted((raw["spectator"], endpoint))) not in law.LABELLING
            read = sector.reads({"joint": counts, "clamps": clamps}, result["frequency"])
            assert read["original_launches"] == receipt["original_launches"]
            assert read["minimum_full_turn_efficiency_lower"] > 0.0259
            assert -0.00125 < read["asymmetry_blind_both_receivers"][1] < 0
            assert 0 < read["asymmetry_blind_both_receivers"][2] < 0.00125
            for sector_id in range(2):
                entry = read["receivers"][str(sector_id)]
                sign = (2 * sector_id - 1) / 5
                for axis in ("asymmetry_blind", "asymmetry_public"):
                    assert entry[axis][1] < sign < entry[axis][2]
                    np.testing.assert_allclose(entry[axis], receipt["receivers"][str(sector_id)][axis], atol=1e-11)
                assert entry["held_time_intervals_overlap"] == 2 * m.T
                assert all(lo < 0 < hi for _, lo, hi in entry["Z_frequency_blind_L_R"])
