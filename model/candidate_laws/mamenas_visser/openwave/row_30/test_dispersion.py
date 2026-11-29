import math

import numpy as np

from model.experiments.mamenas_visser.defect_field import sheet_step
from .__main__ import SHOTS, actual_coin, compare, cosine_bands, packet
from .live_contact import SIGNS, joint_read


def test_time_overlaps_against_independent_two_by_two_trace_on_folded_windings():
    size = 24
    coin = actual_coin(0.51)
    g = abs(np.angle(coin[0, 0]))
    for winding in (-7, -1, 0, 2, 5):
        q = 2 * np.pi * winding / size
        frequency = np.arccos(np.cos(2*g) * np.cos(2*q)) / 2
        waves = [packet(size, winding, i) for i in (0, 1)]
        launch = [w.copy() for w in waves]
        for n in range(1, 13):
            waves = [sheet_step(w, coin, routed=True, reverse_order=n % 2 == 0) for w in waves]
            if n % 2 == 0:
                z = sum(np.vdot(a, b) for a, b in zip(launch, waves, strict=True)) / 2
                np.testing.assert_allclose(z, math.cos(n * frequency), atol=3e-14)


def test_decoder_intersects_all_cosine_aliases_and_can_reject_a_damped_record():
    energy = 0.89
    records = {}
    for n in (2, 4, 8, 16, 32):
        plus = round(SHOTS * (1 + math.cos(n * energy)) / 2)
        records[n] = {"draws": [plus, SHOTS - plus]}
    (left, right), = cosine_bands(records)
    assert left <= energy <= right and right - left < 0.001
    records[32] = {"draws": [SHOTS // 2, SHOTS // 2]}
    assert not cosine_bands(records)


def test_signed_finite_spacing_error_encloses_exact_trace():
    for g in (0.02, 0.12, 0.45):
        for q in (0, -0.03, 0.25, 0.78):
            energy = np.arccos(np.cos(2*g) * np.cos(2*q)) / 2
            result = compare([g, g], [q, q], [energy, energy], [1, 1], [0.25, 0.25])
            error = (energy**2 - g**2 - q**2) / 0.25**2
            low, high = result["finite_spacing_range_on_squared_KG_residual"]
            assert low - 1e-13 <= error <= high + 1e-13


def test_fresh_swaps_leave_spatial_phase_out_of_local_arrivals():
    active = np.array([a + b - 2*c > 0 for a, b, c in SIGNS])
    for coupled, target in ((False, 0.0), (True, 15 / 64)):
        plus, minus = [joint_read(phase, coupled) for phase in (1j, -1j)]
        for counts in (plus, minus):
            np.testing.assert_allclose(counts[active].sum(), 15 / 64, atol=3e-15)
            np.testing.assert_allclose(counts.sum(), 1, atol=3e-15)
        np.testing.assert_allclose((plus - minus)[:, 0].sum(), target, atol=3e-15)
