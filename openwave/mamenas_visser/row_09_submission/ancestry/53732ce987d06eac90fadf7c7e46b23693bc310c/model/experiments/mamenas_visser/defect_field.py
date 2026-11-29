"""Release a local Mamenas-Visser excitation at shared clock ticks on a cubic chart."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.stats import binomtest

from model.candidate_laws.interval_echo.clock import material_replay
from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import federation
from model.experiments.interval_echo_clock.publication import SCHEDULE

from .__main__ import overlap_records, read
from .clock_bridge import SEEDS, follow_bits, phase_probe, projector
from .field_clock import EDGE, MESH_SIZES, PHASE_SHOTS, phase_records

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "defect_field.json"
SHOTS = 262_144
SEED = 430117
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
I4 = np.eye(4)
BETA = np.kron(np.eye(2), Z)
ALPHAS = tuple(np.kron(pauli, X) for pauli in (X, Y, Z))
MODES = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, -1, 1))


def bank(rng, probability):
    if not -1e-11 <= probability <= 1 + 1e-11:
        raise ArithmeticError(f"invalid detector probability {probability}")
    return read(rng, SHOTS, round(float(probability), 12))


def rest_gate(size):
    """Restrict actual registered Kraus columns to the vacuum and two local modes."""
    dt = 2 / size
    contrast = brentq(lambda s: phase_probe(EDGE, s)[3] - dt, *mv.CONTRAST_RANGE)
    generator = phase_probe(EDGE, contrast)[0][:3, :3]
    _, modes = np.linalg.eigh(generator)
    vac = modes[:, 1]
    excited = modes[:, [0, 2]]
    kraus = mv.seam_kraus(EDGE, contrast)
    unitary = kraus[0][:3, :3]
    local = excited.conj().T @ unitary @ excited
    # Each of the two rails has one occupied mode or the same vacuum.
    coin = np.kron(np.eye(2), local)
    if (np.linalg.norm(unitary @ vac - vac) > 2e-12 or
            np.linalg.norm(kraus[1][:, :3]) > 2e-12 or
            np.linalg.norm(coin - expm(-1j * dt * BETA)) > 2e-12):
        raise ArithmeticError("the registered instrument does not realize the declared rest rotation")
    return contrast, coin


def sheet_step(sheet, coin, *, routed, reverse_order=False, inverse=False):
    """One accepted tick, on arrays with axes x, y, z, local mode."""
    backwards = reverse_order != inverse
    rotation = coin.conj().T if inverse else coin
    if not backwards:
        sheet = sheet @ rotation.T
    if routed:
        axes = reversed(range(3)) if backwards else range(3)
        direction = -1 if inverse else 1
        for axis in axes:
            plus = (I4 + ALPHAS[axis]) / 2
            minus = I4 - plus
            sheet = (np.roll(sheet @ plus.T, direction, axis=axis) +
                     np.roll(sheet @ minus.T, -direction, axis=axis))
    return sheet @ rotation.T if backwards else sheet


def fourier_step(size, indices, coin, *, routed, reverse_order=False):
    factors = [coin]
    if routed:
        for k, alpha in zip(indices, ALPHAS, strict=True):
            angle = 2 * np.pi * k / size
            factors.append(np.cos(angle) * I4 - 1j * np.sin(angle) * alpha)
    if not reverse_order:
        factors.reverse()
    return np.linalg.multi_dot(factors) if routed else coin


def real_space(rng):
    size = 8
    contrast, coin = rest_gate(size)
    # Independent booking stocks have the specified Hilbert-Schmidt contrast.
    a, b = np.eye(6)[:2]
    ref = np.sqrt(1 - contrast**2 / 2) * a + contrast / np.sqrt(2) * b
    calibration = overlap_records(projector(a), projector(ref), rng, SHOTS, alpha=.01)
    clock = material_replay(federation(0), SCHEDULE, seed=SEEDS[0])
    bits = [event["tick"] for event in clock["local_events"]]
    if clock["reunion"]["traveller"] != sum(bits) or sum(bits) < 4:
        raise ArithmeticError("shared traveller clock does not reach the release threshold")
    launch = np.zeros((size, size, size, 4), dtype=complex)
    vacuum_amplitudes = launch.copy()
    launch[0, 0, 0, 0] = 1
    station = (1, 1, 1)
    panels = []
    for routed in (False, True):
        wave = launch.copy()
        rows, ticks = [], 0
        for opportunity, bit in enumerate(bits, 1):
            if not bit:
                continue
            ticks += 1
            wave = sheet_step(wave, coin, routed=routed, reverse_order=ticks % 2 == 0)
            position = np.sum(abs(wave)**2, axis=-1)
            if abs(position.sum() - 1) > 1e-11:
                raise ArithmeticError("spatial read lost an outcome")
            # A separate cohort reads a specified corner or home or elsewhere.
            probabilities = np.array([position[0, 0, 0], position[station],
                                      position.sum() - position[0, 0, 0] - position[station]])
            probabilities = np.clip(probabilities, 0, 1)
            probabilities /= probabilities.sum()
            rows.append({"ticks": ticks, "opportunities": opportunity,
                         "home_corner_elsewhere": probabilities.round(12).tolist(),
                         "counts": rng.multinomial(SHOTS, probabilities).tolist()})
            if ticks == 4:
                break
        blank = sheet_step(vacuum_amplitudes, coin, routed=routed)
        recovered = wave
        for tick in range(ticks, 0, -1):
            recovered = sheet_step(recovered, coin, routed=routed, reverse_order=tick % 2 == 0, inverse=True)
        # Two exact binomial intervals have at least 99% simultaneous coverage.
        interval = binomtest(rows[0]["counts"][1], SHOTS).proportion_ci(confidence_level=.995)
        panels.append({"coherent_routing": routed, "readings": rows,
                       "one_tick_corner_interval_joint_99pct": [round(float(interval.low), 12), round(float(interval.high), 12)],
                       "source_off_corner": bank(rng, np.linalg.norm(blank[station])**2),
                       "coherent_return_after_inverse": bank(rng, abs(np.vdot(launch, recovered))**2),
                       "return_with_intermediate_position_read": bank(rng, np.sum(position**2))})
    _, _, detectors, angle = phase_probe(EDGE, contrast)
    prob = follow_bits(mv.seam_kraus(EDGE, contrast), bits[:opportunity], detectors[0], detectors, angle)
    hand = phase_records(contrast, ticks, rng)
    if np.max(abs(prob - np.array([b["born_probability"] for b in hand["quadratures"]]))) > 1e-12:
        raise ArithmeticError("phase hand differs on the actual accepted-bit history")
    return {"size": size, "corner": list(station), "clock_seed": SEEDS[0],
            "released_bits": bits[:opportunity], "phase_radians_per_tick": 2 / size,
            "phase_shots_per_quadrature": PHASE_SHOTS, "hand_at_fourth_tick": hand,
            "booked_contrast": round(contrast, 12), "independent_stock_calibration": calibration,
            "panels": panels}


def continuum(rng):
    timing = json.loads((HERE / "field_clock.json").read_text())["analytic_refinements"]
    rows = []
    for size, hand in zip(MESH_SIZES, timing, strict=True):
        contrast, coin = rest_gate(size)
        dt = 2 / size
        ticks = size // 2
        if (size != hand["size"] or hand["accepted_counter"] != ticks or
                abs(contrast**2 - hand["booked_squared_contrast"]) > 1e-11):
            raise ArithmeticError("the field booking differs from the independent phase calibration")
        time = hand["inferred_chart_time"]
        time_radius = max(time - hand["chart_time_interval"][0], hand["chart_time_interval"][1] - time)
        modes = []
        for indices in MODES:
            coefficients = np.pi * np.array(indices)  # c=1/2 on the unit torus
            hamiltonian = BETA + sum(a * s for a, s in zip(coefficients, ALPHAS, strict=True))
            omega = np.sqrt(1 + coefficients @ coefficients)
            target = expm(-1j * hamiltonian)
            forecast = expm(-1j * time * hamiltonian)
            forward = fourier_step(size, indices, coin, routed=True)
            reverse = fourier_step(size, indices, coin, routed=True, reverse_order=True)
            finite = np.linalg.matrix_power(reverse @ forward, ticks // 2)
            local = np.linalg.matrix_power(fourier_step(size, indices, coin, routed=False), ticks)
            # The palindrome and exact evolution have the same first two derivatives at zero.
            scale = 1 + sum(abs(coefficients))
            allowance = (2 / 3) * dt**2 * (scale**3 + omega**3)
            modes.append({
                "indices": list(indices), "positive_frequency": round(float(omega), 12),
                "native_return": bank(rng, abs(local[0, 0])**2),
                "routed_return": bank(rng, abs(finite[0, 0])**2),
                "continuum_return_at_one": round(float(abs(target[0, 0])**2), 12),
                "continuum_from_phase": round(float(abs(forecast[0, 0])**2), 12),
                "clock_probability_allowance": round(float(omega * time_radius), 12),
                "operator_error_at_one": round(float(np.linalg.norm(finite - target, 2)), 12),
                "product_error_bound": round(float(allowance), 12),
            })
        rows.append({"size": size, "accepted_ticks": ticks, "phase_time": time,
                     "phase_time_interval": hand["chart_time_interval"], "modes": modes})
    return rows


def run():
    rng = np.random.default_rng(SEED)
    return {"schema": "oph.n4_register.defect_field.v1", "law": mv.NAME,
            "seed": SEED, "shots_per_field_bank": SHOTS, "clock_source": "field_clock.json",
            "axes": "Three supplied periodic spatial axes, two first-sector registers per station",
            "mass_input": "One radian per chart time from the booked Mamenas-Visser rest rotation",
            "spatial_control": "Three supplied coherent conditional translations per accepted tick; reverse the factor order at every even tick",
            "defect_readout": "One orthogonal first-sector mode against the axial vacuum",
            "real_space": real_space(rng), "fourier_refinements": continuum(rng)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = parser.parse_args()
    text = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(text)
    elif args.check:
        if text != RECEIPT.read_text():
            raise SystemExit("the replay differs from defect_field.json")
        print("The defect field matches the replay.")
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
