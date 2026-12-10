"""Infer a longitudinal rest gap from two moving modes; withhold the stationary clock."""

import argparse
from hashlib import sha256
import json
from math import acos, ceil, floor, log, pi, sin, sqrt, tau
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from .. import cell_readings as cell
from ..cell_spectrum import INVERSE_REMAINDER
from ..port_transfer import MANIFEST_SHA, port_board

OUT = Path(__file__).with_name("readings.json")
SHOTS = 2**23
GRID = 2**32
TICKS = tuple(2.0**j for j in range(-1, 13))
# At most 128 means enter any inference, including translations and the dimer.
TAIL = 0.005 / 128
CALIBRATION = (1, 3)
HELD = (0, 2, -3)


def draw(label, probability):
    p = round(float(np.clip(probability, 0, 1)) * GRID) / GRID
    seed = int.from_bytes(sha256(label.encode()).digest()[:16], "big")
    return int(np.random.default_rng(seed).binomial(SHOTS, p))


def bounds(observed, copies):
    radius = sqrt(log(2 / TAIL) / (2 * copies)) + 1 / GRID
    return max(0, observed - radius), min(1, observed + radius)


def read_indices(indices, label):
    observed, counts = [], []
    phase_grid = np.exp(1j * tau * np.arange(cell.N) / cell.N)
    for axis, index in enumerate(indices):
        z = phase_grid[index]
        pair = [
            draw(f"{label}/translation/{axis}/{i}", (1 + x) / 2)
            for i, x in enumerate((z.real, z.imag))
        ]
        possible = np.ones(cell.N, dtype=bool)
        for n, coordinate in zip(pair, (phase_grid.real, phase_grid.imag), strict=True):
            lower, upper = bounds(n / SHOTS, SHOTS)
            possible &= (coordinate >= 2 * lower - 1) & (coordinate <= 2 * upper - 1)
        candidates = np.flatnonzero(possible)
        if len(candidates) != 1:
            raise ValueError("The observer cannot resolve the translation index.")
        observed.append(int(candidates[0]))
        counts.append(pair)
    return observed, counts


def trace_return(board, onsite, eta, k):
    indices = cell.K + [k + eta // 2, eta]
    label = f"two-line-return/{eta}/{k}"
    observed, translations = read_indices(indices, label)
    energy, columns = eigh(cell.block(onsite, *(tau * indices / cell.N)))
    keep = (40 <= energy) & (energy < 41)
    if keep.sum() != 2:
        raise ValueError("The single broad aperture must admit exactly two modes.")
    # The source calibration only resolves this whole plane. Using its projector
    # preserves invariance under mixing its columns, including at degeneracy.
    plane = columns[:, keep]
    projected_ports = (plane @ plane.conj().T)[:, [0, 12]]
    if np.linalg.svd(projected_ports, compute_uv=False)[-1] < 1e-4:
        raise ValueError("Source ports fail to span the selected aperture.")
    a, b = np.linalg.qr(projected_ports)[0].T
    probes = [a, (a + b) / sqrt(2), (a + 1j * b) / sqrt(2)]
    probes = [cell.prepare_cell(board, p) for p in probes]
    populations = np.array([abs(columns.conj().T @ p) ** 2 for p in probes])
    raw = []
    for ticks in TICKS:
        evolution = np.exp(-1j * (energy - energy[0]) * pi * ticks)
        returns = abs(populations @ evolution) ** 2
        raw.append(
            [draw(f"{label}/return/{ticks}/{i}", p) for i, p in enumerate(returns)]
        )
    return {
        "translation_indices": observed,
        "translation_xy_bright": translations,
        "return_counts_z_x_y": raw,
    }


def frequency(counts, clock):
    # For three perpendicular input axes, 3 times mean survival minus 2 is
    # cos(full level separation times the wait). Intersect every cosine alias.
    admitted = [(0.0, clock[1])]  # one-exchange-unit width of the coarse aperture
    for ticks, row in zip(TICKS, counts, strict=True):
        lower, upper = bounds(sum(row) / (3 * SHOTS), 3 * SHOTS)
        c_lo, c_hi = max(-1, 3 * lower - 2), min(1, 3 * upper - 2)
        if c_lo > c_hi:
            raise ValueError("The records reject the calibrated two-mode comparison.")
        near, far = acos(c_hi), acos(c_lo)
        overlaps = []
        for low, high in admitted:
            for n in range(floor(ticks * low / tau) - 1, ceil(ticks * high / tau) + 2):
                for u, v in ((-far, -near), (near, far)):
                    begin = max(low, (tau * n + u) / ticks)
                    end = min(high, (tau * n + v) / ticks)
                    if begin <= end:
                        overlaps.append((begin, end))
        admitted = []
        for u, v in sorted(overlaps):
            if admitted and u <= admitted[-1][1]:
                admitted[-1] = (admitted[-1][0], max(admitted[-1][1], v))
            else:
                admitted.append((u, v))
    if len(admitted) != 1:
        raise ValueError(f"Clock has unresolved aliases: {admitted}")
    return np.array(admitted[0]) / 2


def coordinates(indices):
    h, j = np.asarray(indices) - cell.K
    q = (h - j / 2) * tau / cell.N
    u, v = tau * np.array(indices) / cell.N
    return 4 * sin(q / 2) ** 2, abs(1 + np.exp(-1j * u) + np.exp(-1j * v))


def scaled_interval(bounds_pair, coefficient):
    return np.sort(np.asarray(bounds_pair) * coefficient)


def predict(calibration, target_indices, clock):
    xs, squares = [], []
    for indices, half_beat in calibration:
        x, rho = coordinates(indices)
        error = clock[1] * float(INVERSE_REMAINDER) * rho**2
        xs.append(x)
        squares.append(np.maximum(0, half_beat + np.array([-error, error])) ** 2)
    x, rho = coordinates(target_indices)
    alpha = (x - xs[0]) / (xs[1] - xs[0])
    sq = scaled_interval(squares[0], 1 - alpha) + scaled_interval(squares[1], alpha)
    error = clock[1] * float(INVERSE_REMAINDER) * rho**2
    if sq[1] < 0:
        raise ValueError("Both moving intervals reject a real extrapolation.")
    return np.maximum(0, np.sqrt(np.maximum(0, sq)) + np.array([-error, error]))


def nanounits(interval):
    return [floor(float(interval[0]) * 1e9), ceil(float(interval[1]) * 1e9)]


def excite_stationary_mode(board, onsite, indices, predicted_half_beat):
    """Use moving records to choose the waits for a new lower-to-upper switch."""
    energy, modes = eigh(cell.block(onsite, *(tau * np.array(indices) / cell.N)))
    plane = modes[:, (40 <= energy) & (energy < 41)]
    lower, upper = plane.T
    # The phase plate addresses the broad projection of one physical port. Its
    # orientation needs no line energies. The supplied source selects the lower mode.
    port = (plane @ plane.conj().T)[:, 0]
    port = cell.prepare_cell(board, port / np.linalg.norm(port))
    pulse = np.eye(24) + (1j - 1) * np.outer(port, port.conj())
    tipped = pulse @ lower
    single = draw("stationary-switch/gain", abs(np.vdot(upper, tipped)) ** 2)
    gain_band = bounds(single / SHOTS, SHOTS)
    gains = [4 * f * (1 - f) for f in gain_band]
    maximum = 1.0 if gain_band[0] <= 0.5 <= gain_band[1] else max(gains)
    amplitude = (min(gains), maximum)
    records = []
    for fraction in (0.5, 1.0):
        ticks = round(fraction * pi / np.mean(predicted_half_beat))
        angles = ticks * predicted_half_beat
        points = [
            *angles,
            *[
                n * pi / 2
                for n in range(ceil(2 * angles[0] / pi), floor(2 * angles[1] / pi) + 1)
            ],
        ]
        envelope = [sin(a) ** 2 for a in points]
        predicted = (amplitude[0] * min(envelope), amplitude[1] * max(envelope))
        after = modes @ (
            np.exp(-1j * (energy - energy[0]) * pi * ticks) * (modes.conj().T @ tipped)
        )
        probability = abs(np.vdot(upper, pulse.conj().T @ after)) ** 2
        clicks = draw(f"stationary-switch/upper/{ticks}", probability)
        observed = bounds(clicks / SHOTS, SHOTS)
        if max(predicted[0], observed[0]) > min(predicted[1], observed[1]):
            raise ValueError(
                "Moving clocks miss the probability of a stationary transition."
            )
        records.append(
            {
                "wait_ticks": ticks,
                "predicted_upper_probability_ppb": nanounits(predicted),
                "observed_upper_probability_ppb": nanounits(observed),
                "upper_clicks": clicks,
            }
        )
    return {
        "single_pulse_upper_clicks": single,
        "copies_per_setting": SHOTS,
        "two_pulse_switch": records,
    }


def result():
    board = port_board()
    onsite = cell.bonds(board)
    previous = json.loads(cell.OUT.read_text())
    if (
        previous["chart_manifest_sha256"] != MANIFEST_SHA
        or previous["source_owner"] != board.offsets[0]
    ):
        raise ValueError("Mismatched material or clock receipt.")
    clock = (
        np.array(previous["reference_dimer"]["quarter_clock_exposure_per_tick_nano"])
        * 1e-9
    )
    tests = {}
    for eta, ks in ((2, CALIBRATION + HELD), (0, (0,))):
        for k in ks:
            raw = trace_return(board, onsite, eta, k)
            measured = frequency(raw["return_counts_z_x_y"], clock)
            raw["half_beat_nanoradians_per_dimer_tick"] = nanounits(measured)
            tests[(eta, k)] = (raw, measured)
    calibration = [
        (tests[(2, k)][0]["translation_indices"], tests[(2, k)][1]) for k in CALIBRATION
    ]
    for k in HELD:
        raw, held = tests[(2, k)]
        forecast = predict(calibration, raw["translation_indices"], clock)
        raw["forecast_half_beat_nanoradians_per_tick"] = nanounits(forecast)
        if k == 0:
            raw["stationary_switch"] = excite_stationary_mode(
                board, onsite, raw["translation_indices"], forecast
            )
            raw["forecast_transition_nano_exchange_units"] = nanounits(
                2 * forecast / clock[::-1]
            )
            raw["observed_transition_nano_exchange_units"] = nanounits(
                2 * held / clock[::-1]
            )
        if max(held[0], forecast[0]) > min(held[1], forecast[1]):
            raise ValueError(f"The two moving sources miss held setting {k}.")
    at_rest = tests[(2, 0)][0]
    control = tests[(0, 0)][0]
    if (
        at_rest["forecast_half_beat_nanoradians_per_tick"][0]
        <= control["half_beat_nanoradians_per_dimer_tick"][1]
    ):
        raise ValueError(
            "Removing transverse winding fails to distinguish the rest gap."
        )
    return {
        "release": "20261203-electric-seams-v1",
        "manifest_sha256": MANIFEST_SHA,
        "source_owner": board.offsets[0],
        "period": cell.N,
        "copies_per_probe_wait": SHOTS,
        "waits_in_dimer_ticks": TICKS,
        "tick_exposure_nano_interval": previous["reference_dimer"][
            "quarter_clock_exposure_per_tick_nano"
        ],
        "calibration_longitudinal_indices": CALIBRATION,
        "held_longitudinal_indices": HELD,
        "records": {f"eta{eta}_k{k}": raw for (eta, k), (raw, _) in tests.items()},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    body = json.dumps(result(), indent=2) + "\n"
    if args.verify:
        if body != OUT.read_text():
            raise SystemExit("Stationary-gap records differ.")
        print(
            "Verified the moving calibrations, three withheld clocks and zero-winding control."
        )
    else:
        print(body, end="")
