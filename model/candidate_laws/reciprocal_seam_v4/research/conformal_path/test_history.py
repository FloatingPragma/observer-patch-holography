"""History reconstruction, independent rank and pointer controls."""

import json

import numpy as np
import pytest

from . import history, local_clock, one_seam, receiver, sequence
from .sky import read


def load(name):
    return json.loads((receiver.HERE / (name + ".json")).read_bytes())


def test_archive_and_modular_degrees():
    charts = load("history")["charts"]
    assert [c["visible_owners"] for c in charts] == [76, 291, 1202, 4850]
    assert [c["modes"] for c in charts] == [26, 93, 394, 1677]
    for c in charts:
        assert c["index"] == receiver.digest(receiver.RUNS / "manifest.json")
        assert c["archive"] == receiver.digest(
            receiver.RUNS / f"level{c['level']}-seed{c['seed']}.npz"
        )
        available = set(range(1, c["modes"] // 2 + 1))
        for receipt in c["irreducibility"]:
            assert sum(receipt["degrees"]) == c["modes"]
            available &= receiver.possible_degrees(receipt["degrees"])
            assert len(available) == receipt["remaining"]
        assert not available


def test_all_level_one_seams_independent_rank():
    # Direct row reduction over a different prime. A nonzero minor lifts
    # from the finite field to the rationals. No spectral tolerances.
    chart = load("history")["experiment"]
    corners = chart["corners"]
    n = len(corners)
    left, right = np.array(chart["faces"]).T
    p = 65537
    c = np.eye(n, dtype=np.int64)[left] - np.eye(n, dtype=np.int64)[right]
    m = (np.array([6 * pow(x, -1, p) for x in corners])[:, None] * (c.T @ c)) % p
    rows = [c]
    for _ in range(n - 2):
        rows.append((rows[-1] @ m) % p)
    matrices = np.stack(rows, axis=1)
    assert np.count_nonzero(left == right) == 4
    for matrix, x, y in zip(matrices, left, right, strict=True):
        if x == y:
            assert not matrix.any()
            continue
        for i in range(n - 1):
            k = i + np.flatnonzero(matrix[i:, i])[0]
            matrix[[i, k]] = matrix[[k, i]]
            matrix[i] = (matrix[i] * pow(int(matrix[i, i]), -1, p)) % p
            matrix[i + 1 :] = (
                matrix[i + 1 :] - matrix[i + 1 :, i, None] * matrix[i]
            ) % p
        assert np.array_equal(matrix[:, :-1].diagonal(), np.ones(n - 1))


def test_ratio_cancels_unwrapped_phase_and_preserves_order():
    values = np.array(load("probabilities")["vacuum"]["4"])
    k = 2 * values[:, 0] - 1 - 1j * (2 * values[:, 1] - 1)
    changed = k * np.exp(2.9j * np.arange(len(k)))
    obs = np.column_stack([(1 + changed.real) / 2, (1 - changed.imag) / 2])
    known = history.ordered(values)
    np.testing.assert_allclose(history.ordered(obs), known, atol=4e-10)
    np.testing.assert_allclose(
        history.pair_readings(known[:32]), values[1:33], atol=2e-12
    )
    with pytest.raises(ValueError):
        history.ordered([[1, 0.5], [0.5, 0.5]])
    with pytest.raises(ValueError):
        history.error_bound(0.1, 0.2, 10, 1)


def test_independent_predictions_and_held_receiver():
    report = load("history")
    for row in receiver.infer(report["experiment"], load("probabilities")):
        assert row["long_condition"] < 2 and row["short_ratio"] < 1e-13
        for trial in ("vacuum", "calibration"):
            assert row[trial]["max_error"] < 2e-9
            assert row[trial]["bridge_covariance"] < 1e-9
            assert row[trial]["reverse_error"] > 0.54
            assert row[trial]["bound_for_1e-12"] < 0.00017
        assert row["vacuum"]["prediction_at_last"] == pytest.approx(
            [0.336166, 0.953609], abs=1e-6
        )


def test_modes_from_probabilities_only():
    clocks = local_clock.clocks(load("probabilities"))
    assert set(clocks) == {"4", "19"}
    for r in clocks.values():
        assert r["signal"]["rank"] == 26
        assert r["calibration"]["rank"] == 52
        assert r["max_gap_error"] < 2e-5
        assert r["double_clock_error"] > 1
    np.testing.assert_allclose(
        clocks["4"]["signal_angles"], clocks["19"]["signal_angles"], atol=5e-7
    )


def test_four_pointers_and_higher_moments():
    data = sequence.trial()
    persisted = load("sequence")
    for prep in ("vacuum", "broadened", "opposite"):
        assert data[prep]["error"] < 5e-14
        assert len(data[prep]["tables"]) == 8
        for table, saved in zip(
            data[prep]["tables"], persisted[prep]["tables"], strict=True
        ):
            assert table["axis"] == saved["axis"]
            assert len(table["probabilities"]) == 16
            np.testing.assert_allclose(
                table["probabilities"], saved["probabilities"], atol=2e-14
            )
    assert data["broadened"]["recovered"] - data["opposite"]["recovered"] > 0.0002


def test_all_signs_against_single_visit_and_direct_characteristic():
    from itertools import product

    report = load("history")["experiment"]
    pulses, chi = sequence.receiver(report, 4, 4)
    gram = sequence.branch_gram(pulses, chi, "vacuum")
    assert np.min(np.linalg.eigvalsh(gram)) > -1e-12
    expected = load("probabilities")["vacuum"]["4"][1]
    panel = sequence.branch_gram(pulses[:1], chi, "vacuum")
    for axis in range(2):
        assert sequence.joint(panel, [axis])[0] == pytest.approx(
            expected[axis], abs=2e-14
        )
    for signs in product((-1, 0, 1), repeat=4):
        z, combined, _ = sequence.extract(pulses, gram, signs)
        assert z == pytest.approx(chi(combined, "vacuum"), abs=1e-13)


def test_density_from_two_dimensional_chart():
    # Check the reduced spectral integral against the full primitive cell.
    size = 768
    b = np.pi * (2 * (np.arange(size) + 0.5) / size - 1)
    k, l = b[:, None], b[None, :]
    m = 6 - 2 * (np.cos(k) + np.cos(l) + np.cos(k - l))
    raw = np.mean(np.maximum(2 - m, 0) ** 3)
    x, w = np.polynomial.legendre.leggauss(48)
    assert np.sum(w * one_seam.density(x + 1) * (1 - x) ** 3) == pytest.approx(
        raw, abs=1e-9
    )
    wave = np.array([0.5, 1, 2])
    np.testing.assert_allclose(
        one_seam.derivative_power(wave, 1e-4), wave**3, rtol=2e-7
    )


def test_temporal_separation_and_full_sky():
    control = one_seam.temporal(6, 1 / 16, 1)
    example = one_seam.temporal(6, 1 / 128, 24, bins=8192)
    assert control["cross_window_error"] > 0.01
    assert example["cross_window_error"] < 5e-8
    assert example["windows"] == 144
    for key in ["transverse", "longitudinal"]:
        assert example[key] == pytest.approx(read(6)[key], abs=5e-6)
        assert example[key] == pytest.approx(load("one_seam")[-1][key], abs=1e-10)


def test_pooled_counts_do_not_use_held_outcome():
    from . import pool

    chart = load("history")["experiment"]
    records = load("probabilities")
    stored = load("pool")
    keys, weights, counts = pool.design(chart)
    assert pool.HELD not in keys and len(keys) == 26
    assert stored["stops"] == [list(k) for k in keys]
    assert stored["shots_per_preparation"] == 2 * sum(counts) == 180800030
    for prep in ("vacuum", "calibration"):
        source = np.array([records[prep][str(s)][n] for s, n in keys])
        exact = np.exp(weights @ np.log(np.linalg.norm(2 * source - 1, axis=1)))
        target = stored[prep]["held_visibility"]
        assert exact == pytest.approx(target, abs=2e-12)
        band = pool.interval(weights, counts, stored[prep]["hits"], 0.005)
        assert band == pytest.approx(stored[prep]["prediction"], abs=1e-10)
        assert band["lower"] < target < band["upper"]
        # Change the answer before running the simulation again.
        records[prep]["38"][32] = [0.5, 0.5]
    rerun = pool.trial(chart, records)
    assert (
        rerun["vacuum"]["prediction"]["lower"]
        > rerun["calibration"]["prediction"]["upper"]
    )
    for prep in ("vacuum", "calibration"):
        assert rerun[prep]["held_visibility"] == 0
        assert rerun[prep]["prediction"] == pytest.approx(
            stored[prep]["prediction"], abs=1e-10
        )
    assert (
        pool.interval(
            weights, counts, np.repeat(counts[:, None] / 2, 2, axis=1), 0.005
        )["estimate"]
        is None
    )


def test_sequential_kraus_against_truncated_oscillator():
    # Independent implementation. Retain an explicit oscillator vector on
    # every branch, multiply the two Kraus matrices at each time, and
    # compare all branch norms with the Weyl expansion.
    from itertools import product

    from scipy.linalg import expm

    size = 22
    a = np.diag(np.sqrt(np.arange(1, size)), 1)
    q = np.sqrt(history.KAPPA / 2) * (a + a.T)
    p = -1j * np.sqrt(history.KAPPA / 2) * (a - a.T)
    pulses = [np.array([np.cos(t), np.sin(t)]) * 0.04 for t in (0, 0.41, 0.82, 1.23)]

    def characteristic(z, _):
        return np.exp(-history.KAPPA * (z @ z) / 4)

    panel = sequence.branch_gram(pulses, characteristic, "vacuum")
    drives = [
        np.exp(-1j * sequence.ALPHA) * expm(1j * (x * q + y * p)) for x, y in pulses
    ]
    for settings in product((0, 1), repeat=4):
        vectors = [np.eye(size)[:, 0]]
        for axis, drive in zip(settings, drives, strict=True):
            vectors = [
                (v + r * 1j**axis * (drive @ v)) / 2 for v in vectors for r in (1, -1)
            ]
        direct = [np.linalg.norm(v) ** 2 for v in vectors]
        np.testing.assert_allclose(
            sequence.joint(panel, settings), direct, atol=1e-14, rtol=0
        )
