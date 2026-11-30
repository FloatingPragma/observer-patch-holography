"""Hold back late detector stops and diagnose the poles of the retained word."""

import argparse
import gzip
from hashlib import sha256
import json
from math import asin
from pathlib import Path

import numpy as np
from scipy.linalg import eig
from scipy.special import betaincinv

from model.experiments.mamenas_visser_formation import dynamic_slice as sim

from . import measure as fixed
from . import signed_ensemble as signed


TIMES = tuple(range(48, 129))
TRAIN = 48
SEEDS = (2026113451, 2026113467)
TAIL = 0.01 / (2 * 2**16)


def layer(size, word, parity):
    positive = np.zeros((size, size))
    branches = [(positive, 1)]
    for a, b, phase in word:
        if a % 2 != parity:
            continue
        positive[a, a] = positive[a, b] = positive[b, a] = positive[b, b] = 0.5
        if phase is not None:
            negative = np.zeros_like(positive)
            negative[a, a] = negative[b, b] = 0.5
            negative[a, b] = negative[b, a] = -0.5
            branches.append((negative, phase))
    return branches


def transfer(size, word):
    first, second = (layer(size, word, i) for i in (1, 0))
    final_negative = {a for a, _, phase in word if a % 2 == 0 and phase is not None}
    basis = []
    quiet_columns = []
    for a in range(0, size, 2):
        positive = np.zeros(size)
        positive[a : a + 2] = 2**-0.5
        quiet_columns.append(len(basis))
        basis.append(positive)
        if a in final_negative:
            negative = positive.copy()
            negative[a + 1] *= -1
            basis.append(negative)
    chart = np.array(basis).T
    full = [(chart.T @ b @ a, c * d) for a, c in first for b, d in second]
    reduced = [(branch @ chart, weight) for branch, weight in full]
    matrix = sum(weight * np.kron(branch, branch) for branch, weight in reduced)
    values, left, right = eig(matrix, left=True, right=True)
    quiet_chart = chart[:, quiet_columns]
    quiet_values, quiet_modes = np.linalg.eigh(
        quiet_chart.T @ first[0][0] @ quiet_chart
    )
    return (
        chart,
        full,
        matrix,
        (values, left, right),
        (quiet_values, quiet_chart @ quiet_modes),
    )


def merge_residue(entries, pole, residue):
    for entry in entries:
        if abs(entry[0] - pole) < 2e-10:
            entry[1] += residue
            return
    entries.append([pole, residue])


def spectrum(
    chart,
    branches,
    matrix,
    eigensystem,
    quiet_system,
    source,
    reference,
    end,
    sign,
    law,
):
    if sign < 0:
        matrix = matrix.conj()
        eigensystem = tuple(item.conj() for item in eigensystem)
    init = sum(
        (weight if sign > 0 else np.conj(weight))
        * np.outer(branch @ source, (branch @ reference).conj())
        for branch, weight in branches
    ).ravel()
    detector = np.kron(chart[end], chart[end]) / 2
    values, left, right = eigensystem
    remaining = np.flatnonzero(abs(values) >= 0.95)
    entries = []
    while len(remaining):
        pole = values[remaining[0]]
        group_mask = abs(values[remaining] - pole) < 2e-10
        group = remaining[group_mask]
        remaining = remaining[~group_mask]
        # A whole degenerate eigenspace is paired before its residue is read.
        left_block = left[:, group].conj().T
        right_block = right[:, group]
        overlap = left_block @ right_block
        if np.linalg.cond(overlap) > 1e9 or np.linalg.norm(overlap) < 1e-10:
            raise ArithmeticError("Unresolved left and right block for a retained pole")
        residue = (detector @ right_block) @ np.linalg.solve(overlap, left_block @ init)
        merge_residue(entries, pole, residue)

    quiet_values, quiet_modes = quiet_system
    s = (quiet_modes.T @ source) * quiet_modes[end]
    r = (quiet_modes.T @ reference) * quiet_modes[end]
    for i, left_value in enumerate(quiet_values):
        for j, right_value in enumerate(quiet_values):
            pole = left_value * right_value
            if pole >= 0.95:
                merge_residue(entries, pole, -s[i] * r[j].conj() * pole / 2)
    retained = [
        [pole.real, pole.imag, residue.real, residue.imag]
        for pole, residue in sorted(entries, key=lambda item: -abs(item[0]))
        if abs(residue) >= 1e-10
    ]

    signal, reference = source.copy(), reference.copy()
    for step in range(1, TIMES[-1] + 1):
        signal, reference = fixed.quiet.project(signal), fixed.quiet.project(reference)
        if step in TIMES:
            quiet = signal[end] * reference[end].conj() / 2
            np.testing.assert_allclose(
                detector @ init - quiet, law[step][1], atol=3e-14, rtol=0
            )
        if step < TIMES[-1]:
            init = matrix @ init
    return retained


def read_counts(station, law, planted=0):
    result = []
    for step, (accepted, cross, other, unmarked, losses) in law.items():
        phase = np.exp(1j * planted * (step - TIMES[0]))
        cross *= phase
        result.append(
            [
                station.draw(
                    [
                        (accepted + c) / 2,
                        (accepted - c) / 2,
                        other,
                        unmarked,
                        sum(losses),
                    ]
                )
                for c in (cross.real, cross.imag)
            ]
        )
    return result


def read_intervals(counts):
    events = np.asarray(counts, dtype=np.int64)[:, :, :2]
    starts = fixed.SHOTS
    lower = betaincinv(np.maximum(1, events), starts - events + 1, TAIL)
    upper = betaincinv(events + 1, np.maximum(1, starts - events), 1 - TAIL)
    lower = np.where(events == 0, 0, lower)
    upper = np.where(events == starts, 1, upper)
    means = (events[..., 0] - events[..., 1]) / starts
    lo = lower[..., 0] - upper[..., 1]
    hi = upper[..., 0] - lower[..., 1]
    error = np.maximum(means - lo, hi - means)
    return means[:, 0] + 1j * means[:, 1], np.linalg.norm(error, axis=1)


def recurrence(z, radii):
    best = (0.0, None)
    for step in (8, 16, 24, 32, 40):
        for i in range(len(z) - 2 * step):
            j, k = i + step, i + 2 * step
            difference = abs(z[i] * z[k] - z[j] ** 2)
            radius = (
                abs(z[i]) * radii[k]
                + abs(z[k]) * radii[i]
                + radii[i] * radii[k]
                + 2 * abs(z[j]) * radii[j]
                + radii[j] ** 2
            )
            if difference / radius > best[0]:
                best = (difference / radius, [TIMES[i], TIMES[j], TIMES[k]])
    return best


def forecast(banks):
    panels = [read_intervals(counts) for counts in banks]
    z, radius = panels[0]
    training, errors = z[:TRAIN], radius[:TRAIN]
    if np.max(abs(training) - errors) <= 0:
        return {"resolved_signal": False}
    x, y = training[:-1], training[1:]
    dx, dy = errors[:-1], errors[1:]
    numerator = np.vdot(x, y)
    error = np.sum(abs(x) * dy + abs(y) * dx + dx * dy)
    pole = numerator / np.vdot(x, x)
    phase_radius = asin(min(1.0, error / abs(numerator)))
    profile = pole ** np.arange(len(TIMES))
    amplitude = np.vdot(profile[:TRAIN], training) / np.vdot(
        profile[:TRAIN], profile[:TRAIN]
    )
    predicted = amplitude * profile[TRAIN:]
    held_diffs = [abs(z[TRAIN:] - predicted) / radius[TRAIN:] for z, radius in panels]
    return {
        "resolved_signal": True,
        "measured_train_increment": float(np.angle(pole)),
        "train_increment_radius_99": phase_radius,
        "fitted_survival_amplitude": abs(pole),
        "held_failures_99": [
            int(np.count_nonzero(scores > 1)) for scores in held_diffs
        ],
        "largest_held_error_over_radius": [
            float(np.max(scores)) for scores in held_diffs
        ],
        "recurrence_error_over_radius_and_words": [
            recurrence(*panel) for panel in panels
        ],
    }


def run(protocol):
    cfg = sim.read_protocol(protocol)
    path = fixed.HERE / "full_long_zero_cycle.json"
    addresses = fixed.validate_loop(
        cfg, sim.certified_gateways(cfg, 202), fixed.cycle_from_file(path)
    )
    witness_path = fixed.HERE / "long_observer_fragment.json.gz"
    witness, rows = fixed.fragment_witness(witness_path)
    if any(rows[owner][0] & (1 << port) for owner, port in addresses):
        raise ValueError("Expected the measured first-sector route")
    a, b, end = fixed.pivot_and_receiver(addresses)
    ground, (x, y), _ = fixed.native_axes(addresses, a, b)
    modes = ((x + 1j * y) / np.sqrt(2), (x - 1j * y) / np.sqrt(2))
    word = signed.compatible_word(addresses, ground, modes)
    chart, branches, matrix, eigensystem, quiet_system = transfer(len(addresses), word)
    stations = tuple(fixed.Station(seed) for seed in SEEDS)
    laws = []
    for winding in fixed.WINDINGS:
        source = fixed.winding_mode(len(addresses), a, winding)
        reference = np.zeros_like(source)
        reference[a - 1 : a + 1] = 2**-0.5
        for sign in (1, -1):
            law = signed.reduce_word(source, a, end, word, sign, False, stops=TIMES)
            poles = spectrum(
                chart,
                branches,
                matrix,
                eigensystem,
                quiet_system,
                source,
                reference,
                end,
                sign,
                law,
            )
            spatial = [fixed.spatial(station, source) for station in stations]
            counts = [read_counts(station, law) for station in stations]
            row = {
                "winding": winding,
                "circular_sign": sign,
                "spatial_counts": spatial,
                "counts": counts,
                "single_line_held": forecast(counts),
                "diagnostic_slow_poles": poles,
            }
            if winding == sign == 1:
                control = [
                    read_counts(station, law, fixed.CLOCK_CONTROL)
                    for station in stations
                ]
                row["planted_control"] = {
                    "counts": control,
                    "single_line_held": forecast(control),
                }
            laws.append(row)
    assert sum(station.banks for station in stations) * 2 < 2**16
    return {
        "protocol_sha256": sha256(protocol.read_bytes()).hexdigest(),
        "design_sha256": sha256(
            (fixed.HERE / "MODE_DESIGN.md").read_bytes()
        ).hexdigest(),
        "route": [[str(owner), port] for owner, port in addresses],
        "witness": witness,
        "detector": end,
        "clock_words": TIMES,
        "training_words": TIMES[:TRAIN],
        "seeds": SEEDS,
        "starts_per_bank": fixed.SHOTS,
        "compressed_dimensions": list(chart.shape),
        "transfer_dimension": len(matrix),
        "records": laws,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.protocol)
    payload = (
        json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    receipt = fixed.HERE / "mode_isolation.json.gz"
    if args.write:
        with receipt.open("xb") as stream:
            stream.write(gzip.compress(payload, mtime=0))
    elif gzip.decompress(receipt.read_bytes()) != payload:
        raise ValueError("Mode-isolation records differ")
    for row in result["records"]:
        print(row["winding"], row["circular_sign"], row["single_line_held"])


if __name__ == "__main__":
    main()
