import gzip
import itertools
import json
import math

import numpy as np
from scipy.linalg import expm

from . import __main__ as meter


def test_two_endpoint_current_uses_the_registered_kraus_service():
    phi, *_ = meter.read_inputs()
    settings = meter.prepare_settings(phi)
    _, _, basis, _, _ = settings
    logical = np.pad(basis, ((0, 3), (0, 0)))
    projectors = np.kron(logical, logical)
    ops = meter.law.pair_kraus(meter.law.seam_kraus((0, 1), math.sqrt(phi)))
    for source in meter.INPUTS:
        a, b = map(int, source)
        v = np.kron(logical[:, a], logical[:, b])
        rho = np.outer(v, v.conj())
        for _ in range(4):
            rho = meter.law.channel(ops, rho)
        table = np.diag(projectors.conj().T @ rho @ projectors).real.reshape(3, 3)
        np.testing.assert_allclose(table, meter.alternatives("frozen", 4, source, False, settings)[0][1],
                                   atol=2e-14, rtol=0)


def test_live_booking_words_with_fresh_sacrificial_specimens():
    settings = meter.prepare_settings(meter.read_inputs()[0])
    _, u, basis0, basis_live, _ = settings
    u = u[:3, :3]
    for arm, basis in (("live", basis_live), ("live_original_frame", basis0)):
        cal = meter.polarimeter(basis, True)
        for label in meter.INPUTS:
            a, b = map(int, label)
            direct = {}
            for bits in itertools.product((0, 1), repeat=4):
                left, right = basis[:, a], basis[:, b]
                prob = 1.
                for bit in bits:
                    # A direct SWAP projection on two independent pure stocks.
                    pair = np.outer(left, right)
                    negative = np.linalg.norm((pair - pair.T) / 2)**2
                    prob *= negative if bit else 1 - negative
                    if bit:
                        left, right = u @ left, u @ right
                k = sum(bits)
                table = np.outer(abs(basis.conj().T @ left)**2, abs(cal.conj().T @ right)**2)
                direct[k] = direct.get(k, 0.) + prob * table
            compressed = dict(meter.alternatives(arm, 4, label, True, settings))
            for k, table in direct.items():
                np.testing.assert_allclose(table, compressed.get(k, np.zeros((3, 3))),
                                           rtol=0., atol=3e-14)


def test_conserving_control_on_the_full_pair_tensor():
    u, _, f, _, angle = meter.prepare_settings(meter.read_inputs()[0])
    for logical in (np.pad(f[:, :2], ((0, 3), (0, 0))), np.eye(len(u))[:, [0, 3]]):
        states = [np.kron(logical[:, a], logical[:, b]) for a, b in itertools.product(range(2), repeat=2)]
        coupling = np.outer(states[1], states[2].conj())
        step = expm(-1j * (coupling + coupling.conj().T) * (7 * angle / 2))
        for i, label in enumerate(meter.INPUTS):
            v = step @ states[i]
            full = np.array([abs(np.vdot(w, v))**2 for w in states]).reshape(2, 2)
            expected = meter.exchange_probabilities(*map(int, label), 7, angle)
            np.testing.assert_allclose(expected[:2, :2], full, atol=2e-14, rtol=0)
            np.testing.assert_allclose(full.sum(), 1., atol=2e-14, rtol=0)


def test_coincident_capacities_clocks_and_all_original_starts():
    results = json.loads((meter.HERE / "results.json").read_text())
    raw = json.loads(gzip.decompress((meter.HERE / "counts.json.gz").read_bytes()))
    assert len(raw["labs"]) == 2
    for lab, banks in zip(results["labs"], raw["labs"], strict=True):
        for arm, times in banks.items():
            assert set(map(int, times)) == set(meter.TIMES)
            for t, labels in times.items():
                assert set(labels) == set(meter.INPUTS)
                for label, rows in labels.items():
                    for entries in rows.values():
                        assert sum(sum(counts) for _, counts in entries) == meter.N
                    if t == "0":
                        h = np.array(rows["both_charges"][0][1]).reshape(3, 3)
                        assert h[tuple(map(int, label))] == meter.N
            if arm.startswith("sector_") and arm != "sector_exchange":
                assert lab[arm]["seventh_stop"]["10"]["opposite_transfer"][2] < 6e-8
        frozen, live, exchange = (lab[a]["seventh_stop"] for a in ("frozen", "live", "exchange"))
        assert frozen["01"]["opposite_transfer"][1] > .997 and frozen["00"]["total_charge_changed"][1] > .999
        assert live["10"]["opposite_transfer"][1] > .627 and live["10"]["total_charge_changed"][1] > .239
        assert live["00"]["total_charge_changed"][2] < 6e-8
        assert exchange["10"]["opposite_transfer"][1] > .998
        assert max(x["total_charge_changed"][2] for x in exchange.values()) < 6e-8
        assert lab["independent_chart_W_interval"][1] < lab["frozen"]["frequency_from_short_long"][1]
        limits = lab["live"]["held_fringe"]
        assert limits["complex_residual"] < limits["joint_complex_radius"]
        assert .495 < limits["measured_visibility"] < .497


def test_stopping_law_includes_all_words_timeouts_and_equal_inputs():
    direct = {}
    for word in itertools.product((0, 1), repeat=6):
        fired = 0
        for t, bit in enumerate(word, 1):
            fired += bit
            if fired == 3:
                break
        direct[t, fired] = direct.get((t, fired), 0.) + 2**-6
    assert direct == {(t, j): p for t, j, p in meter.stop_histories(3, True, deadline=6)}
    assert meter.stop_histories(3, False, deadline=6) == [(6, 0, 1.)]
    assert meter.lowest_exchange(25, (0., 0., 1.)) == 0.
    results = json.loads((meter.HERE / "results.json").read_text())
    raw = json.loads(gzip.decompress((meter.HERE / "counts.json.gz").read_bytes()))
    for lab, banks in zip(results["labs"], raw["stopping_banks"], strict=True):
        stop = lab["stop_clock"]
        assert stop["stop_after_fires"] == 25 and stop["deadline"] == 96
        assert stop["all_start_exchange_lower_from_calibration"] > .99979
        assert stop["orthogonal_input_timeout_probability"] < 5e-7
        for label in meter.INPUTS:
            row = stop["source_dependent"][label]
            assert row["correct_exchange"][1] > .9996
            assert sum(sum(h) for _, h in banks["source_dependent"][label]) == meter.N
            if label[0] == label[1]:
                assert row["timeout"][0] == 1
                assert stop["independent_comparison_stocks"][label]["total_charge_changed"][1] > .9998
            else:
                assert row["total_charge_changed"][1] > 0
