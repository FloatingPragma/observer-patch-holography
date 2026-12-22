"""Finite-ring position, displacement and failure-inclusive inference regressions."""

import gzip
import json

import numpy as np
import pytest

from model.experiments.mamenas_visser_family_measurements.repair_inertia.__main__ import (
    trace_flight,
)
from . import detector as meter
from .__main__ import HERE


def test_spatial_quadrants_match_direct_position_evolution():
    size, ticks = 64, 18
    coin = np.diag(np.exp(1j * np.array([-0.19, 0.19])))
    sites = np.arange(size)
    for sign in (-1, 1):
        qs = 2 * np.pi * np.array(sorted([sign * 2, sign * 3])) / size
        modes = [meter.source_mode(coin, q, True) for q in qs]
        wave = sum(
            np.exp(1j * q * sites)[:, None] * spin
            for q, (_, spin) in zip(qs, modes, strict=True)
        )
        wave /= np.sqrt(2 * size)
        for routed in (False, True):
            output = trace_flight(wave.copy(), coin, ticks, routed)
            measured = (abs(output) ** 2).reshape(4, size // 4, 2).sum(axis=(1, 2))
            shifted = [
                np.linalg.matrix_power(
                    meter.returning_wave(coin, q, routed), ticks // 2
                )
                @ spin
                for q, (_, spin) in zip(qs, modes, strict=True)
            ]
            np.testing.assert_allclose(
                meter.position_bins(*shifted, size), measured, atol=3e-14
            )


def test_displacement_pointer_counts_the_local_shift_and_recovers_gap():
    q, gap = 2 * np.pi * 23 / (meter.LENGTH * 64), 6e-5
    coin = np.diag([np.exp(-1j * gap), np.exp(1j * gap)])
    _, spin = meter.source_mode(coin, q, True)
    marked = np.zeros((16, 2), complex)
    marked[8] = spin
    moved = trace_flight(marked, coin, 2, True)
    fractions = (abs(moved) ** 2).sum(axis=1)
    v = fractions[10] - fractions[6]
    assert fractions[10] == pytest.approx(abs(np.vdot(meter.RIGHT, coin @ spin)) ** 2)
    assert meter.read_mass(64, 23, v, "current")[0] == pytest.approx(
        64 * gap, rel=2e-10
    )
    dq = 2 * np.pi / (meter.LENGTH * 64)
    secant = (meter.band_angle(q + dq, gap) - meter.band_angle(q, gap)) / dq
    assert meter.read_mass(64, 23, secant, "grating")[0] == pytest.approx(
        64 * gap, rel=1e-10
    )


def test_all_cohorts_and_reserved_counters_replay():
    result = json.loads((HERE / "results.json").read_bytes())
    counts = json.loads(gzip.decompress((HERE / "counts.json.gz").read_bytes()))
    for lab, raw in counts["labs"].items():
        total_banks = 0
        for mesh, records in raw["ruler"].items():
            for k, v in records.items():
                assert v["decoded"] == int(k)
                assert (
                    len(v["positive_XY"]) == (int(mesh) * meter.LENGTH).bit_length() - 1
                )
                total_banks += 2 * len(v["positive_XY"])
        for source in raw["sources"].values():
            for pair in source.values():
                for detector in pair.values():
                    for k in [
                        "left_stay_right_refused",
                        "at_launch_quadrants_refused",
                        "at_stop_quadrants_refused",
                    ]:
                        assert sum(detector[k]) == meter.SHOTS
                    total_banks += 5
        assert total_banks * 2 < meter.COMPARISONS
        for readings in result["motion"][lab].values():
            for method in ("current", "grating"):
                lower, upper = readings[method]["selected"]["gap_interval"]
                other = readings[method]["held"]["gap_interval"]
                assert lower <= other[1] and other[0] <= upper
                bias = readings[method]["selected"]["drift_bias_interval"]
                assert bias[0] <= 0 <= bias[1]


def test_randomized_rail_agrees_with_two_explicit_material_measurements():
    from . import unpolarized

    mesh, k, lag = 32, 256, 1024
    z = 0.999999 * np.exp(-0.0012j)
    q = 2 * np.pi * k / (mesh * meter.LENGTH)
    c = np.diag([z, z.conjugate()]) / abs(z)
    b = meter.returning_wave(c, q, True)
    first = [b @ c.conj().T @ np.outer(u, u.conj()) @ c for u in unpolarized.X_BASIS.T]
    between = np.linalg.matrix_power(b, lag - 1)
    # Tracing an unpolarized plane after both projective outcomes.
    p = np.array(
        [np.linalg.norm(y @ between @ x, "fro") ** 2 / 2 for x in first for y in first]
    )
    bank = unpolarized.lag_data(z, mesh, k, np.random.default_rng(4811))
    data = np.asarray(bank[str(lag)])
    np.testing.assert_allclose(data[:4] / sum(data[:4]), p, atol=3e-5)
    assert abs(sum(p) - 1) < 1e-11
    result = json.loads((HERE / "unpolarized.json").read_text())
    raw = json.loads(
        gzip.decompress((HERE / "unpolarized_counts.json.gz").read_bytes())
    )
    comparisons = 0
    for lab, recipes in raw.items():
        for name, source in recipes.items():
            if name in ("free", "parked"):
                banks = [source]
            else:
                banks = list(source.values())
            for setting in banks:
                for lags in setting.values():
                    for row in lags.values():
                        assert sum(row) == meter.SHOTS
                        comparisons += 1
        assert result["free"][lab]["opposite_sign_pairs"] == 0
        for chart in ("L12", "L13", "independent_charts"):
            boot = result["motion"][lab][chart + "/64/terminal"]
            assert boot["winding"] == 1
    assert comparisons < meter.COMPARISONS
