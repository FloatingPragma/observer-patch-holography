"""Measure a raw clock after handoff and compare moved material with emitted energy."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import beta

from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return.instrument import (
    MESH,
    loaded_source,
    mass,
    rest,
    source,
)
from .instrument import compare, embed, eraser, hand_bins, law, receiver


HERE = Path(__file__).resolve().parent
SHOTS = 2**24
SEEDS = [361143, 361177]
CAP = 4096
ALPHA = 0.01
LOG = math.log(2 * CAP / ALPHA)


def draw(rng, probabilities):
    p = np.asarray(probabilities).clip(0.0, 1.0)
    if abs(p.sum() - 1) > 2e-11:
        raise ArithmeticError("Unaccounted source trial")
    return rng.multinomial(SHOTS, p / p.sum()).tolist()


def frac(k, n):
    if not n:
        return None
    tail = ALPHA / (2 * CAP)
    return [
        float(beta.ppf(tail, k, n - k + 1)) if k else 0.0,
        float(beta.isf(tail, k + 1, n - k)) if k < n else 1.0,
    ]


def read_hand(rng, rho, u, frame, admission):
    rows = {}
    phases = []
    for dt in (0, MESH):
        word = np.linalg.matrix_power(u, dt)
        bins = hand_bins(word @ rho @ word.conj().T, frame, admission)
        counts = [draw(rng, p) for p in bins]
        means = [(a - b) / (a + b + x) for a, b, x, _ in counts]
        radii = [math.sqrt(2 * LOG / (a + b + x)) for a, b, x, _ in counts]
        z = complex(*means)
        error = math.hypot(*radii)
        resolved = abs(z) > error
        phases.append((z, math.asin(error / abs(z))) if resolved else None)
        rows[str(dt)] = {
            "xy_counts": counts,
            "visibility": abs(z),
            "visibility_lower": max(0.0, abs(z) - error),
            "visibility_upper": abs(z) + error,
        }
    interval = None
    if all(item is not None for item in phases):
        (z, dz), (zz, dzz) = phases
        angle = np.angle(zz * z.conjugate())
        interval = [float(angle - dz - dzz), float(angle + dz + dzz)]
    return {"stops": rows, "radians_per_round_trip": interval}


def calibrate_bins(energies, emitted, rng):
    readings = []
    duration = 0.25
    for energy in energies[1:]:
        phase = np.exp(1j * duration * energy)
        counts = [
            draw(rng, [(1 + x) / 2, (1 - x) / 2]) for x in (phase.real, phase.imag)
        ]
        z = complex(*[(p - m) / SHOTS for p, m in counts])
        angle = np.angle(z)
        angular_error = math.asin(math.sqrt(4 * LOG / SHOTS) / abs(z))
        if not angular_error < angle < math.pi - angular_error:
            raise ArithmeticError(
                "Emission energy is unresolved in the clock's winding range"
            )
        nu = float(angle / duration)
        error = angular_error / duration
        readings.append({"xy_plus_minus": counts, "energy": nu, "error": error})
    means = [r["energy"] for r in readings]
    estimate = np.dot(means, emitted[1:]) / SHOTS
    # Conditional on this independent calibration, the fitted energies are fixed
    # bounded scores. Replacing the fitted scores by true ones adds max(error).
    margin = (max(means) - min(means)) * math.sqrt(LOG / (2 * SHOTS)) + max(
        r["error"] for r in readings
    )
    return {
        "bin_clocks": readings,
        "inferred_mean": float(estimate),
        "mean_interval": [float(estimate - margin), float(estimate + margin)],
    }


def port_reading(ex, original, contrast, labels, lab, rng, calibration_rng, port):
    blank = min(
        q
        for q in range(12)
        if labels[q] == 0 and tuple(sorted((port, q))) in law.LABELLING
    )
    u, raw, frame, _, _ = source(ex, port, contrast)
    _, vacant, _, _, _ = source(ex, blank, contrast)
    a, b = embed(raw, 1), embed(vacant, 0)
    if not labels[port]:
        raise ValueError("The archived source was not occupied")
    rec = {}
    for arm in ("fresh", "retained", "exchange"):
        settings = {}
        for legend, left, right in (("00", b, b), ("10", a, b), ("11", a, a)):
            branches = compare((port, blank), left, right, arm)
            counts = draw(rng, [row[3] for row in branches])
            total_in = sum(int(x) for x in legend)
            violations = sum(
                n
                for n, row in zip(counts, branches, strict=True)
                if row[1] + row[2] != total_in
            )
            row = {
                "sign_words": counts,
                "total_changes": violations,
                "change_interval": frac(violations, SHOTS),
            }
            if legend == "10":
                admission, rho = receiver(branches)
                arrived = sum(
                    n
                    for n, event in zip(counts, branches, strict=True)
                    if event[1:3] == (0, 1)
                )
                row["arrivals"] = arrived
                row["arrival_interval"] = frac(arrived, SHOTS)
                fidelity = float(np.vdot(raw, rho @ raw).real)
                plus = (1 + fidelity) / 2
                sw = draw(
                    rng, [admission * plus, admission * (1 - plus), 1 - admission]
                )
                row["swap_plus_minus_refused"] = sw
                sw_interval = frac(sw[0], sw[0] + sw[1])
                row["fidelity_interval"] = (
                    [max(0, 2 * d - 1) for d in sw_interval] if sw_interval else None
                )
                if admission:
                    row["arriving_clock"] = read_hand(rng, rho, u, frame, admission)
                    rho_modes = frame.conj().T @ rho @ frame
                    dephased = frame @ np.diag(np.diag(rho_modes)) @ frame.conj().T
                    row["dephased"] = read_hand(rng, dephased, u, frame, admission)
            settings[legend] = row
        rec[arm] = settings
    weights = frame.conj().T @ raw
    energies = -MESH * np.angle(np.diag(frame.conj().T @ u @ frame))
    emission = {}
    for centre in (1.0, 2.0):
        levels, probs = eraser(weights, energies, centre)
        bins = draw(rng, probs)
        mean = float(np.dot(levels, bins) / SHOTS)
        radius = (max(levels[1:]) - min(levels[1:])) * math.sqrt(LOG / (2 * SHOTS))
        emission[str(centre)] = {
            "calibrated_store_levels": levels.tolist(),
            "released_bins": bins,
            "joint_disposition": "source empty, receiver occupied for every enabled emission",
            "mean_release": mean,
            "mean_interval_with_exact_instrument_levels": [
                mean - radius,
                mean + radius,
            ],
            "radar": calibrate_bins(levels, bins, calibration_rng),
        }
    original_rate = original["labs"][lab]["ports"][str(port)]["clock"]["raw"][
        "rate_per_radar_period_99"
    ]
    return {
        "archive_occupied_empty": [port, blank],
        "original_clock_99": original_rate,
        "arms": rec,
        "fresh_material_empty_store": [SHOTS, 0, 0, 0],
        "emission_controls": emission,
    }


def run():
    ex, optical, _, _ = loaded_source()
    orig_path = HERE.parent / "weighed_return/results.json"
    raw = orig_path.read_bytes()
    original = json.loads(raw)
    if original["cell_sha256"] != optical["cell_excerpt_sha256"]:
        raise ValueError("Clock and optical-source archives differ")
    labs = []
    labels = rest.sphere.first_word(ex)
    for li, seed in enumerate(SEEDS):
        rng = np.random.default_rng(seed)
        calibration_rng = np.random.default_rng(seed + 1_000_000)
        labs.append(
            {
                str(p): port_reading(
                    ex,
                    original,
                    optical["contrast"],
                    labels,
                    li,
                    rng,
                    calibration_rng,
                    p,
                )
                for p in mass.PORTS
            }
        )
    return {
        "schema": "mv.ow03.clock-handoff.v1",
        "seeds": SEEDS,
        "clock_archive_sha256": sha256(raw).hexdigest(),
        "level_cell_mesh": [13, 0, MESH],
        "material_excerpt_sha256": original["cell_sha256"],
        "protocol_sha256": sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        "optical_calibration_sha256": sha256(
            (HERE / "CALIBRATION.md").read_bytes()
        ).hexdigest(),
        "shots_per_setting": SHOTS,
        "simultaneous_confidence": 1 - ALPHA,
        "cap": CAP,
        "sign_word_order": ["+00", "+01", "+10", "+11", "-00", "-01", "-10", "-11"],
        "labs": labs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--check", action="store_true")
    group.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    text = json.dumps(run(), indent=1, allow_nan=False) + "\n"
    path = HERE / "results.json"
    if opts.write:
        path.write_text(text)
    elif text != path.read_text():
        raise SystemExit("Raw clock transfer or energy readings differ")
    print(
        "Reproduced both ports, transported clock hands and complete emission energy controls."
    )


if __name__ == "__main__":
    main()
