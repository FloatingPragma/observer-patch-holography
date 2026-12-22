"""Two-arm, all-sign phase reads through the first public sector commitment."""

import math
from hashlib import sha256
from pathlib import Path

import numpy as np

from ...clock_readout import angle_read, material_hand, run_cli, signed_error
from ..autonomous_modes.portability.replay import AcquisitionSampler
from .source import CUTS, discovery, kernel_hash, reported_phase, transport

HERE = Path(__file__).resolve().parent
DESIGN = "2c720444aa9e99e189662f9f9c199270214c3951fae01935f066e7d373fc92ce"
SHOTS = 2**22
FAMILY = 4096
RADIUS = signed_error(SHOTS, FAMILY)
LABS = (307103, 307109)
WINDINGS = (1, -1, 2)


def counts(rng, weights):
    values = np.asarray(weights, dtype=float)
    if values.min() < -2e-13 or abs(values.sum() - 1) > 2e-12:
        raise ValueError("incomplete detector")
    values = np.maximum(values, 0)
    # The compatibility API uses a fixed binomial sampling convention.
    return rng.multinomial(SHOTS, values / values.sum()).tolist()


def cartesian(rng, amplitude, accepted=1.0):
    return {axis: counts(rng, [(accepted + x) / 2, (accepted - x) / 2, 1 - accepted])
            for axis, x in (("X", amplitude.real), ("Y", amplitude.imag))}


def observed(bank):
    return complex(*[(bank[a][0] - bank[a][1]) / SHOTS for a in ("X", "Y")])


def any_frequency_gap(banks):
    a, b, c = (abs(observed(x)) for x in banks)
    return a - 2 * b - c - 4 * math.sqrt(2) * RADIUS


def known_frequency_residual(banks, cosine):
    a, b, c = map(observed, banks)
    z = a + c - 2 * cosine * b
    allowance = (2 + 2 * abs(cosine)) * RADIUS
    return [[v - allowance, v + allowance] for v in (z.real, z.imag)]


def acquire_board(rng, level):
    board, owners, rails, kernels = transport(level)
    n = len(owners)
    result = {"owners": list(owners), "rails": rails.tolist(), "kernel": {}, "discoveries": {},
              "localized_sector": {}, "winding": {}}
    for label, t in CUTS.items():
        if t:
            integer, denominator = kernels[t]
            probability = np.asarray(integer[:, 0], dtype=float) / float(denominator)
            result["kernel"][label] = {"denominator": str(denominator),
                                      "all_numerators_sha256": kernel_hash(integer, denominator)}
        else:
            probability = np.zeros(board.n)
            probability[rails[0]] = 0.5
        result["localized_sector"][label] = counts(rng, probability)
    for quarter in (0, 1, 2, -1):
        phi = quarter * math.pi / 2
        result["discoveries"][str(quarter)] = {
            key: counts(rng, discovery(n, phi, changed))
            for key, changed in (("native", False), ("balanced_complex_swap", True))}
    for winding in WINDINGS:
        q = 2 * math.pi * winding / n
        wave = {"source_neighbor_XY": cartesian(rng, np.exp(1j * q)), "stops": {}}
        for label, t in CUTS.items():
            if t:
                integer, denominator = kernels[t]
                admitted, public_phase = reported_phase(rails, np.asarray(integer, float) / float(denominator),
                                                         winding)
                physical = cartesian(rng, public_phase / (2 * n), admitted / (2 * n))
                first_owner = cartesian(rng, 1.0 + 0j)
                current_owner = cartesian(rng, public_phase, admitted)
            else:
                physical = cartesian(rng, 1.0 + 0j)
                first_owner = current_owner = None
            wave["stops"][label] = {"joint": physical, "flag_first_owner": first_owner,
                                    "flag_current_owner": current_owner,
                                    "coherent_translation": cartesian(rng, np.exp(-1j * q * t)),
                                    "coherent_idle": cartesian(rng, 1.0 + 0j)}
        wave["tests"] = {}
        for name, a, b in (("before_reverse", "first", "second"), ("full_sweeps", "forward", "reverse")):
            stops = [wave["stops"][i] for i in ("launch", a, b)]
            wave["tests"][name] = {
                "all_real_frequencies_gap_lower": any_frequency_gap([s["joint"] for s in stops]),
                "translation_recurrence_XY_99": known_frequency_residual(
                    [s["coherent_translation"] for s in stops], math.cos(q * CUTS[a])),
                "idle_recurrence_XY_99": known_frequency_residual([s["coherent_idle"] for s in stops], 1)}
        result["winding"][str(winding)] = wave
    return result


def run():
    if sha256((HERE / "DESIGN.md").read_bytes()).hexdigest() != DESIGN:
        raise ValueError("changed frozen protocol")
    labs = {}
    for seed in LABS:
        rng = AcquisitionSampler(seed)
        hands = {str(t): material_hand((0, 1), 1, np.sqrt(2), t, rng, SHOTS) for t in (0, 1, 2)}
        labs[str(seed)] = {"hand": hands, "clock_radians_99": {t: angle_read(h, FAMILY) for t, h in hands.items()},
                           "boards": {str(20 * 4**l): acquire_board(rng, l) for l in range(3)}}
    tests = [test for lab in labs.values() for board in lab["boards"].values()
             for wave in board["winding"].values() for test in wave["tests"].values()]
    return {"schema": "oph.mv.row30.sector-fringe.v1", "design_sha256": DESIGN, "shots": SHOTS,
            "simultaneous_signed_radius_99": RADIUS, "labs": labs, "summary": {
                "native_windows": len(tests),
                "native_real_recurrences_rejected": sum(t["all_real_frequencies_gap_lower"] > 0 for t in tests),
                "smallest_native_gap_lower": min(t["all_real_frequencies_gap_lower"] for t in tests),
                "translation_recurrences_supported": sum(all(l <= 0 <= h for l,h in
                    t["translation_recurrence_XY_99"]) for t in tests),
                "idle_recurrences_supported": sum(all(l <= 0 <= h for l,h in
                    t["idle_recurrence_XY_99"]) for t in tests)}}


if __name__ == "__main__":
    run_cli(__file__, run)
