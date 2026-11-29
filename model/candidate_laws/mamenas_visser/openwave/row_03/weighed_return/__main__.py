"""Read the freely returned material and test its independently weighed component."""

import hashlib
import json
import math

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.clock_readout import run_cli
from model.candidate_laws.mamenas_visser.openwave.row_02.acquisition import histogram
from .instrument import (
    EPS,
    HELD,
    MESH,
    SHOTS,
    TRAIN,
    cartesian,
    coherence,
    difference,
    loaded_source,
    mass,
    optics,
    phase_discrepancy,
    recoil,
    rest,
    source,
    unwrap,
)

SEEDS = (3700311, 3700312)


def light_clock(bits, rng):
    # Two massless guide pulses move in opposite directions and reflect at sites ±32.
    # Both first return to home after 64 accepted steps. Offered-but-idle slots hold.
    mirror = MESH // 2
    position = np.array([0, 0])
    direction = np.array([-1, 1])
    target = {0, 1, mirror // 2, mirror, 3 * mirror // 2, MESH, *TRAIN, *HELD}
    records, words, offered = [], 0, 0
    while True:
        if words in target:
            counts = []
            for x in position:
                expected = np.zeros(2 * mirror + 1)
                expected[x + mirror] = 1
                counts.append(histogram(rng, expected, SHOTS)["draws"])
            records.append(
                {"offered_slots": offered, "words": words, "address_counts": counts}
            )
        if words == max(target):
            break
        while bits[offered % len(bits)] == 0:
            offered += 1
        offered += 1
        words += 1
        position += direction
        direction = np.where(np.abs(position) == mirror, -direction, direction)
    for entry in records:
        if entry["words"] % MESH == 0 and any(
            v[mirror] != SHOTS for v in entry["address_counts"]
        ):
            raise ArithmeticError(
                "missing proper-time radar return on the stationary bench"
            )
    return records


def direct(ket, u, modes, mode, rng):
    host, circle, mirror = modes.T
    raw = np.outer(ket, ket.conjugate())
    keep = None
    if mode == "positive_selected":
        keep = abs(np.vdot(circle, ket)) ** 2
        raw = np.outer(circle, circle.conjugate())
    if mode == "dephased":
        raw = modes @ np.diag(np.diag(modes.conj().T @ raw @ modes)) @ modes.conj().T
    if mode == "retarder":
        fired = np.outer(circle, circle.conjugate()) + np.outer(
            mirror, mirror.conjugate()
        )
        u = (np.eye(3) + np.expm1(-3j / (16 * MESH)) * fired) @ u
    stops, reads = {}, {}
    for n in sorted({*TRAIN, *HELD}):
        evolved = np.linalg.matrix_power(u, n)
        counts = cartesian(evolved @ raw @ evolved.conj().T, rng, keep=keep)
        z, eps = coherence(counts, host, circle)
        reads[n] = (z, eps)
        stops[str(n)] = {
            "cartesian": counts,
            "z_real_imag": [z.real, z.imag],
            "visibility_99": [max(0.0, abs(z) - eps), min(1.0, abs(z) + eps)],
        }
    phases = {n: difference(reads[0], reads[n]) for n in reads}
    result = {
        "stops": stops,
        "phase_from_launch": {str(n): v for n, v in phases.items()},
    }
    if all(v is not None for v in phases.values()):
        result["rate_per_radar_period_99"] = unwrap(phases)
    return result


def transfer_reader(coin, windings, admission, rng, routed):
    p = abs(windings[0] - windings[1]) * optics.FREQUENCY_UNIT
    bounds = [-math.pi * MESH / 2, math.pi * MESH / 2]
    records = []
    for n in (2, MESH, MESH * 16):
        rest_phase = rest.eigen_return(coin, 0, n, routed)
        kicked = rest.eigen_return(coin, p / MESH, n, routed)
        z = rest_phase * np.conj(kicked)
        xy = [
            histogram(
                rng,
                [admission * (1 + v) / 2, admission * (1 - v) / 2, 1 - admission],
                SHOTS,
            )["draws"]
            for v in (z.real, z.imag)
        ]
        zhat = complex(*[(counts[0] - counts[1]) / SHOTS for counts in xy])
        delta = math.asin(math.sqrt(2) * EPS / abs(zhat))
        angle = np.angle(zhat)
        dt = n / MESH
        lo = math.ceil((dt * bounds[0] - angle - delta) / math.tau)
        hi = math.floor((dt * bounds[1] - angle + delta) / math.tau)
        if lo != hi:
            raise ArithmeticError("ambiguous momentum echo")
        bounds = [
            max(bounds[0], (angle + lo * math.tau - delta) / dt),
            min(bounds[1], (angle + lo * math.tau + delta) / dt),
        ]
        records.append({"words": n, "positive_negative_refused_XY": xy, "turns": lo})
    return {
        "chart_momentum": p,
        "counts": records,
        "transfer_per_radar_period_99": bounds,
    }


def intersect(rows):
    return [max(x[0] for x in rows), min(x[1] for x in rows)]


def per_port(excerpt, optical, scans, idx, port, rng):
    old = optical["labs"][idx]["ports"][str(port)]
    u, raw, modes, coin, fired = source(excerpt, port, optical["contrast"])
    keep = abs(np.vdot(modes[:, 1], raw)) ** 2
    if fired != old["booked_services"] or abs(keep - old["source_admission"]) > 2e-12:
        raise ArithmeticError("source mismatch between optical and clock readers")
    energies = {}
    if port in mass.PORTS:
        for key, row in old["optical"].items():
            if key.startswith(("moving/", "parked/", "retarder/")):
                energies[key] = recoil(scans[idx][str(port)][key], row)
    labels = ["raw", "positive_selected", "dephased"]
    if port == 4:
        labels.append("retarder")
    clocks = {k: direct(raw, u, modes, k, rng) for k in labels}
    if any(
        "rate_per_radar_period_99" in clocks[k]
        for k in ("positive_selected", "dephased")
    ):
        raise ArithmeticError("an undriven coherence was assigned to a diagonal input")
    result = {
        "booked_services": fired,
        "admission_to_optical_plus": keep,
        "clock": clocks,
        "redecoded_optical": energies,
    }
    if port not in mass.PORTS:
        if "rate_per_radar_period_99" in clocks["raw"]:
            raise ArithmeticError("the blank produced an axial/circular clock")
        return result
    moving = [r["finite_mass"] for k, r in energies.items() if k.startswith("moving/")]
    optical_mass = intersect(moving)
    raw_freq = clocks["raw"]["rate_per_radar_period_99"]
    if min(raw_freq[1], optical_mass[1]) < max(raw_freq[0], optical_mass[0]):
        raise ArithmeticError("optical weighing disagrees with the raw return")
    differences = {}
    for n in HELD:
        forecast = [n / MESH * x for x in optical_mass]
        differences[str(n)] = phase_discrepancy(
            clocks["raw"]["phase_from_launch"][str(n)], forecast
        )
        if not differences[str(n)][0] <= 0 <= differences[str(n)][1]:
            raise ArithmeticError("the held optical-mass phase forecast failed")
    result["mass_on_guide_99"] = optical_mass
    result["held_phase_residual_98"] = differences
    result["rate_minus_mass_98"] = [
        raw_freq[0] - optical_mass[1],
        raw_freq[1] - optical_mass[0],
    ]
    probe = {}
    for energy in mass.INCIDENCES:
        target = energies[f"moving/{energy}"]
        reads = {
            k: transfer_reader(coin, target["signed_windings"], keep, rng, r)
            for k, r in (("parked", False), ("guided", True))
        }
        a, b = reads["parked"]["transfer_per_radar_period_99"]
        if not a <= 0 <= b < target["energy_transfer"][0]:
            raise ArithmeticError(
                "the parked clock did not separate zero and optical recoil"
            )
        g = reads["guided"]["transfer_per_radar_period_99"]
        if max(g[0], target["energy_transfer"][0]) > min(
            g[1], target["energy_transfer"][1]
        ):
            raise ArithmeticError("the guided clock missed the measured optical recoil")
        probe[str(energy)] = reads
    result["independent_momentum_clock"] = probe
    return result


def run():
    """Read the raw source, the weighed component and the actual guided/parked recoil."""
    excerpt, optical, scans, cadences = loaded_source()
    labs, summary = [], []
    for i, seed in enumerate(SEEDS):
        rng = np.random.default_rng(seed)
        clock = light_clock(cadences[i], rng)
        ports = {
            str(p): per_port(excerpt, optical, scans, i, p, rng)
            for p in (*mass.PORTS, 7)
        }
        summary.append(
            {
                p: {
                    "raw_frequency": r["clock"]["raw"].get("rate_per_radar_period_99"),
                    "mass": r.get("mass_on_guide_99"),
                    "raw_visibility_at_launch": r["clock"]["raw"]["stops"]["0"][
                        "visibility_99"
                    ],
                }
                for p, r in ports.items()
            }
        )
        labs.append({"seed": seed, "opposite_light_clock": clock, "ports": ports})
    return {
        "schema": "mv.openwave.03.weighed-return.v1",
        "level": 13,
        "cell": 0,
        "cell_sha256": optical["cell_excerpt_sha256"],
        "clock_mesh": MESH,
        "shots_per_setting": SHOTS,
        "posted_contrast": optical["contrast"],
        "optical_counts_sha256_uncompressed": optical["scans_sha256_uncompressed"],
        "optical_record_sha256": hashlib.sha256(
            (mass.HERE / "results.json").read_bytes()
        ).hexdigest(),
        "labs": labs,
        "summary": summary,
    }


if __name__ == "__main__":
    run_cli(__file__, run)
