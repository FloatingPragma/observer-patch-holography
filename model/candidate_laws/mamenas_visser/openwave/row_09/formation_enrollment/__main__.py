"""Join an archived formation booking to new same-product observer records."""

import argparse
from functools import lru_cache
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation.dynamic_slice import rotation

from ...clock_readout import angle_read, signed_error
from ...row_02.acquisition import analyzers, histogram, mode_frame, projector
from ...row_30.native_record.routing import evolve, route
from ..weak_inertia.__main__ import (
    FAMILY,
    PHASE_SHOTS,
    SWAP,
    admitted_periods,
    completed_source,
    inertia_interval,
    preparation,
    probabilities,
    pulse,
    qpilot,
    shared_clock,
    velocity_square,
)
from .source_records import archive_record, setting_for, source_frame, source_instrument, source_records

HERE = Path(__file__).resolve().parent
SEEDS = (949201, 949219)
FLIGHT_SHOTS = 2**58
WINDINGS = (1, -1, 2, -2)
LIGHTNESS_GATE = 0.3
EDGE = (0, 1)


@lru_cache
def emitted_route(sector, k):
    """Audit the route on the output of the actual enrolled source operation."""
    setting = setting_for(k)
    frame, values = source_frame(sector, k)
    blank, outgoing = frame[:, 1], frame[:, 2]
    source = source_instrument(sector, k)
    native = rotation(*EDGE, k)
    _, circular = mode_frame(EDGE, sector, setting)
    rails = np.column_stack((circular.conj(), circular)) @ (
        np.array([[1., 1.], [1., -1.]]) / math.sqrt(2)
    )
    right, left = rails.T
    coin = rails.conj().T @ native @ rails
    positive = (np.eye(36) + SWAP) / 2
    pb = projector(blank)
    split = np.column_stack((np.kron(blank, right), np.kron(left, blank)))
    entry = np.column_stack((np.kron(right, blank), np.kron(left, blank)))
    divider = np.kron(pb + projector(left), pb + projector(right)) @ positive
    gather = np.kron(np.eye(6), pb) @ positive
    errors = [
        np.max(abs(source["receiver_density"] - projector(outgoing))),
        abs(source["emission_probability"] - 0.5),
        np.max(abs(native @ blank - blank)),
        np.max(abs(native @ rails - rails @ coin)),
        np.max(abs(coin.conj().T @ coin - np.eye(2))),
        np.max(abs(divider @ entry - split / 2)),
        np.max(abs(gather @ split - entry / 2)),
        np.max(abs(abs(rails.conj().T @ outgoing)**2 - 0.5)),
    ]
    for rail in (right, left):
        pol = pb + projector(rail)
        errors.append(np.max(abs(pol @ outgoing - rail * np.vdot(rail, outgoing))))
        errors.append(np.max(abs(pol @ blank - blank)))
    direct = np.kron(law.SECTORS[sector], law.SECTORS[1 - sector])
    exchanged = np.kron(law.SECTORS[1 - sector], law.SECTORS[sector])
    for sign in (1, -1):
        branch = (np.eye(36) + sign * SWAP) / 2
        errors.append(np.max(abs(direct @ branch @ direct - direct / 2)))
        errors.append(np.max(abs(exchanged @ branch @ direct - sign * SWAP @ direct / 2)))

    # Check the actual local grating and neighboring-pair read consumed by qpilot.
    gap = float(values[2] - values[1])
    generator = frame @ np.diag(values) @ frame.conj().T
    for n in (8, 16, 32):
        for winding in WINDINGS:
            q = math.tau * winding / n
            gate = expm(-1j * ((-q) % math.tau) / gap * generator)
            errors.append(np.max(abs(gate @ outgoing - np.exp(1j * q) * outgoing)))
            errors.append(np.max(abs(gate @ blank - blank)))
            for plate in (0., -math.pi / 2):
                pair = (np.kron(outgoing, blank)
                        + np.exp(1j * (q + plate)) * np.kron(blank, outgoing)) / math.sqrt(n)
                minus = law.probability(projector(pair), np.eye(36) - positive)
                errors.append(abs(minus - (1 - math.cos(q + plate)) / n))
    if gap <= 0 or max(errors) > 2e-11:
        raise ArithmeticError("source, guide and detector frames disagree")
    return blank, outgoing, coin, max(errors)


def correlation(rng, level, coin, winding, lag):
    """Launch both polarizers on copies of the product and count terminal rails."""
    guide = route(level)
    n = len(guide["A"])
    q = math.tau * winding / n
    counts = []
    stops = []
    for launch_rail in (0, 1):
        field = np.zeros((n, 2), dtype=complex)
        field[:, launch_rail] = np.exp(1j * q * np.arange(n)) / math.sqrt(n)
        for _ in range(lag):
            field = 4 * evolve(field, coin, guide)
        p = probabilities((abs(field)**2).sum(axis=0))
        present, fates = completed_source(rng, level, FLIGHT_SHOTS)
        for idx in range(n):
            kept = int(rng.binomial(present, (2 * n - idx - 1) / (2 * n - idx)))
            fates.append({"kind": "launch_polarizer_refusal", "A_index": idx,
                          "count": present - kept})
            present = kept
        present = admitted_periods(rng, level, present, lag, fates)
        counts.append(rng.multinomial(present, p).tolist())
        stops.extend(dict(fate, launch_rail=launch_rail) for fate in fates)
    accepted = sum(map(sum, counts))
    if accepted + sum(fate["count"] for fate in stops) != 2 * FLIGHT_SHOTS:
        raise ArithmeticError("flight loses original starts")
    signed = (counts[0][0] + counts[1][1] - counts[0][1] - counts[1][0]) / accepted
    error = signed_error(accepted, FAMILY)
    return {
        "original_starts": 2 * FLIGHT_SHOTS,
        "accepted": accepted,
        "launch_terminal_rail_counts": counts,
        "terminal_stops": stops,
        "correlation_interval_99": [max(-1., signed - error), min(1., signed + error)],
    }


def panel_bundle(rng, level, sector, k):
    if k == 0:
        return {"status": "zero booking has no positive standing gap"}
    blank, outgoing, coin, audit_error = emitted_route(sector, k)
    clock = shared_clock(rng, 1)
    initial = projector((blank + outgoing) / math.sqrt(2))
    density = law.channel(law.seam_kraus(EDGE, setting_for(k)), initial)
    standing = {
        axis: histogram(rng, [law.probability(density, p) for p in analyzers(blank, outgoing, axis)],
                        PHASE_SHOTS)
        for axis in ("X", "Y")
    }
    left, right = angle_read(standing, FAMILY)
    standing_gap = [-right, -left]
    if standing_gap[0] <= 0:
        raise ArithmeticError("standing gap has no positive resolved ordering")
    panels = {}
    for winding in WINDINGS:
        spatial = qpilot(rng, level, winding)
        first = correlation(rng, level, coin, winding, 1)
        second = correlation(rng, level, coin, winding, 2)
        velocity = velocity_square(first, second)
        inertia = inertia_interval(spatial["q_interval_99"], velocity)
        gap_from_flight = [math.atan(t) for t in inertia]
        if max(gap_from_flight[0], standing_gap[0]) > min(gap_from_flight[1], standing_gap[1]):
            raise ArithmeticError("held standing and flight intervals disagree")
        panels[str(winding)] = {
            "spatial": spatial,
            "first": first,
            "second": second,
            "speed_squared_interval_99": velocity,
            "inertia_interval_99": inertia,
            "standing_gap_from_flight_99": gap_from_flight,
        }
    return {
        "clock": clock, "standing": standing, "standing_gap_99": standing_gap, "panels": panels,
        "source_guide_operator_residual": audit_error,
    }


def ratio_to_reference(bundle, reference):
    tlo, thi = bundle["clock"]["elapsed_hand_angle_interval_99"]
    rlo, rhi = reference["clock"]["elapsed_hand_angle_interval_99"]
    for winding, panel in bundle["panels"].items():
        lo, hi = panel["inertia_interval_99"]
        base_lo, base_hi = reference["panels"][winding]["inertia_interval_99"]
        panel["ratio_to_fixed_reference_interval_99"] = [lo / base_hi * tlo / rhi,
                                                        hi / base_lo * thi / rlo]


def run():
    """Replay all archived posting classes; read the actual emitted products."""
    archive = archive_record()
    source = source_records()
    labs = {}
    extrema = {str(sector): [1., 0.] for sector in (0, 1)}
    extrema_by_k = {str(k): {str(s): [1., 0.] for s in (0, 1)} for k in range(1, 9)}
    light = heavy = 0
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        levels = {}
        for level in range(3):
            reference = panel_bundle(rng, level, 0, 4)
            pulses = pulse(rng, level, setting_for(4))
            cohorts = {}
            for sector in (0, 1):
                bundles = {}
                for k in range(9):
                    bundle = panel_bundle(rng, level, sector, k)
                    bundles[str(k)] = bundle
                    if k == 0:
                        continue
                    ratio_to_reference(bundle, reference)
                    for panel in bundle["panels"].values():
                        lo, hi = panel["ratio_to_fixed_reference_interval_99"]
                        for extent in (extrema[str(sector)], extrema_by_k[str(k)][str(sector)]):
                            extent[0] = min(lo, extent[0])
                            extent[1] = max(hi, extent[1])
                        light += hi < LIGHTNESS_GATE
                        heavy += lo > LIGHTNESS_GATE
                cohorts[str(sector)] = bundles
            levels[str(level)] = {"port_ids": list(route(level)["A"]), "pulses": pulses,
                                  "reference": reference, "cohorts": cohorts}
        labs[str(seed)] = levels
    passed = extrema["1"][1] < LIGHTNESS_GATE < extrema["0"][0]
    return {
        "schema": "oph.mv.formation_enrollment_decay.v1",
        "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        "archive": archive,
        "source": source,
        "geometry_and_coherent_preparation": {str(level): preparation(level) for level in range(3)},
        "labs": labs,
        "summary": {
            "finite_lightness_gate": LIGHTNESS_GATE,
            "passes_frozen_lightness_gate": passed,
            "by_sector_inertia_ratio_99": extrema,
            "by_k_and_sector_inertia_ratio_99": extrema_by_k,
            "light_panels": light,
            "heavy_panels": heavy,
        },
    }


def rounded_payload(record):
    def canonical(value):
        if isinstance(value, dict):
            return {k: canonical(v) for k, v in value.items()}
        if isinstance(value, (list, tuple)):
            return [canonical(v) for v in value]
        if isinstance(value, (float, np.floating)):
            return round(float(value), 12) or 0.
        if isinstance(value, np.integer):
            return int(value)
        return value
    return json.dumps(canonical(record), separators=(",", ":"), allow_nan=False).encode() + b"\n"


def main():
    parser = argparse.ArgumentParser(description=run.__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = parser.parse_args()
    record = run()
    path = HERE / "records.json.gz"
    payload = rounded_payload(record)
    if args.write:
        path.write_bytes(gzip.compress(payload, mtime=0))
    if args.check and gzip.decompress(path.read_bytes()) != payload:
        raise SystemExit("The formation enrollment receipt changed")
    print(json.dumps(record["summary"], indent=2))


if __name__ == "__main__":
    main()
