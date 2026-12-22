"""Test the gauge-paper quadrupole on the same finite charged-family line dictionary."""

import argparse
import json
from itertools import combinations
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as mv
from .__main__ import current

HERE = Path(__file__).resolve().parent
INCIDENCE = HERE.parent / "sphere_effort/bookings.json"
ME = 0.51099895069
SHOTS = 2**28


def words(currents):
    ds = currents
    gates = [
        mv.seam_unitary(mv.seam_terms(ds[a], ds[b]), np.sqrt(2))
        for a, b in mv.LABELLING
    ]
    incident = json.loads(INCIDENCE.read_bytes())["incident_seam_indices"]
    for p, edges in enumerate(incident):
        for mask in range(1, 32):
            u = np.eye(6, dtype=complex)
            for j, i in enumerate(edges):
                if mask >> j & 1:
                    u = gates[i] @ u
            blocks = [u[:3, :3], u[3:, 3:]]
            yield p, mask, blocks


def ordered_pairs(u):
    phases, axes = np.linalg.eig(u)
    angles = np.angle(phases)
    seq = np.argsort(angles)
    angles, axes = angles[seq], axes[:, seq]
    return [
        (abs(np.angle(np.exp(1j * (angles[i] - angles[j])))), (i, j), axes[:, [i, j]])
        for i, j in combinations(range(3), 2)
    ]


def read(line, rng, t=1):
    angle, _, vectors, unitary = line
    a, b = vectors.T
    a = a / np.linalg.norm(a)
    b = b / np.linalg.norm(b)
    if abs(np.vdot(a, b)) > 1e-9:
        raise ArithmeticError("unresolved eigenspace at selected extremum")
    launch = (a + b) / np.sqrt(2)
    finish = np.linalg.matrix_power(unitary, t) @ launch
    axes = [launch, (a + 1j * b) / np.sqrt(2)]
    counts = [
        int(rng.binomial(SHOTS, np.clip(abs(np.vdot(v, finish)) ** 2, 0, 1)))
        for v in axes
    ]
    signed = 2 * np.array(counts) / SHOTS - 1
    observed = abs(np.arctan2(signed[1], signed[0]))
    # Simultaneous bound for both means, extrema, models, times and readers.
    error = np.arcsin(
        np.sqrt(2) * np.sqrt(2 * np.log(2 * 32 / 0.01) / SHOTS) / np.linalg.norm(signed)
    )
    return {
        "ticks_of_five_appointments": t,
        "plus_in_phase_quadrature": counts,
        "principal_radians": observed / t,
        "interval": [max(0.0, observed - error) / t, min(np.pi, observed + error) / t],
    }


def panel(model, rng):
    extremes = [None, None]
    within_max = 0
    levels = []
    zero = 0
    for port, mask, blocks in words(current(model)):
        shared = []
        for s, u in enumerate(blocks):
            for gap, pair, axes in ordered_pairs(u):
                if gap < 1e-9:
                    zero += 1
                    continue
                key = [port, mask, s, *pair]
                row = (gap, key, axes, u)
                if extremes[0] is None or gap < extremes[0][0] - 1e-12:
                    extremes[0] = row
                if extremes[1] is None or gap > extremes[1][0] + 1e-12:
                    extremes[1] = row
                shared.append(gap)
                levels.append(gap)
        within_max = max(within_max, max(shared) / min(shared))
    largest, smallest = max(levels), min(levels)
    labs = []
    # Extra cycles enlarge the weak low-line phase; the one-cycle coarse read
    # bounds it to the first multiple-cycle branch without a spectral assumption.
    t_low = 8
    for _ in range(2):
        lo, hi = extremes
        coarse = read(lo, rng)
        if coarse["interval"][1] * t_low >= np.pi:
            raise ArithmeticError("low line cannot be unwrapped")
        low, high = read(lo, rng, t_low), read(hi, rng)
        labs.append(
            {
                "low_coarse": coarse,
                "low": low,
                "high": high,
                "span": high["principal_radians"] / low["principal_radians"],
                "span_interval": [
                    high["interval"][0] / low["interval"][1],
                    high["interval"][1] / low["interval"][0],
                ],
            }
        )
    return {
        "setting": model,
        "positive_addressed_transitions": len(levels),
        "zero_below_1e_9": zero,
        "distinct_positive_to_1e_9": len(set(np.round(levels, 9))),
        "ordered_extrema": [
            {"port_mask_sector_eigenpair": row[1], "radians_per_word": row[0]}
            for row in extremes
        ],
        "global_span": largest / smallest,
        "greatest_span_one_common_word": within_max,
        "max_MeV_with_lightest_as_electron": ME * largest / smallest,
        "independent_labs": labs,
    }


def simple(obj):
    if isinstance(obj, float):
        return round(float(obj), 10)
    if isinstance(obj, list):
        return [simple(x) for x in obj]
    if isinstance(obj, dict):
        return {k: simple(v) for k, v in obj.items()}
    return obj


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("--check", action="store_true")
    args = a.parse_args()
    rng = np.random.default_rng(1014871)
    out = {
        "schema": "oph.mv.gauge.five_seam_spectrum.v1",
        "fixed_squared_contrast": 2,
        "shots": SHOTS,
        "PDG_electron_MeV": ME,
        "PDG_muon_over_electron": 105.6583755 / ME,
        "PDG_tau_over_electron": 1776.93 / ME,
        "arms": [panel(model, rng) for model in ("registered", "paper")],
    }
    data = json.dumps(simple(out), indent=2, allow_nan=False) + "\n"
    dst = HERE / "lines.json"
    if args.check:
        if dst.read_text() != data:
            raise SystemExit("Five-seam spectrum differs")
        print("Reproduced both current settings and all held line measurements.")
    else:
        dst.write_text(data)
