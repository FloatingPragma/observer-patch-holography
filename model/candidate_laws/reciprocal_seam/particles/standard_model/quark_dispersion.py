"""Clock the first translation-mode spacing of the matched-spectator assemblies."""

import argparse
import json
from itertools import combinations
from math import asin, atan2, cos, log, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix

from .quark_spectroscopy import apparatus


HERE = Path(__file__).resolve().parent
OUT = HERE / "quark-dispersion.json"
SEED = 2026120392
SHOTS = 1 << 16
EXPOSURES = [2.0**e for e in range(-6, 26)]
N_SERIES = 9


def image(filling, mapping):
    groups, parity = [], 1
    for original in filling:
        moved = tuple(mapping[i] for i in original)
        inversions = sum(a > b for a, b in combinations(moved, 2))
        parity *= (-1) ** inversions
        groups.append(tuple(sorted(moved)))
    return tuple(groups), parity


def signed_states(length, colours, weak):
    sites = tuple(range(length))
    states = [
        (c, w)
        for c in combinations(sites, colours)
        for w in combinations([i for i in sites if i not in c], weak)
    ]
    index = {s: i for i, s in enumerate(states)}
    rows, cols, vals = [], [], []
    for i, state in enumerate(states):
        occupied = set(state[0] + state[1])
        diagonal = 0
        for left in sites:
            right = (left + 1) % length
            swap = list(sites)
            swap[left], swap[right] = right, left
            target, sign = image(state, swap)
            rows.append(index[target])
            cols.append(i)
            vals.append(-sign * 0.5)
            diagonal += 0.5 + 8 * ((left in occupied) != (right in occupied))
        rows.append(i)
        cols.append(i)
        vals.append(diagonal)
    size = len(states)
    h = coo_matrix((vals, (rows, cols)), shape=(size, size)).tocsr()
    assert (h - h.T).nnz == 0
    shift = tuple((x + 1) % length for x in sites)
    orbits, used = [], set()
    for initial in states:
        if initial in used:
            continue
        current, sign, members = initial, 1, []
        while current not in used:
            used.add(current)
            members.append((index[current], sign))
            current, step = image(current, shift)
            sign *= step
        assert current == initial
        orbits.append((members, sign))
    localized = (tuple(range(colours)), tuple(range(colours, colours + weak)))
    return h, orbits, index[localized]


def spectrum(h, orbits, seed_index, length, j):
    rows, cols, weights = [], [], []
    rank = 0
    for members, sign in orbits:
        # exp(i*k*period) must equal the signed return of this orbit.
        doubled = (2 * j * len(members)) % (2 * length)
        if doubled != (0 if sign == 1 else length):
            continue
        for t, (index, parity) in enumerate(members):
            rows.append(index)
            cols.append(rank)
            weights.append(
                parity * np.exp(-2j * pi * j * t / length) / sqrt(len(members))
            )
        rank += 1
    p = coo_matrix((weights, (rows, cols)), shape=(h.shape[0], rank)).tocsr()
    block = (p.conj().T @ h @ p).toarray()
    energies, vectors = eigh(block, subset_by_index=(0, min(1, rank - 1)), driver="evr")
    wave = p @ vectors[:, 0]
    residual = float(np.linalg.norm(h @ wave - energies[0] * wave))
    assert residual < 5e-13
    if rank > 1:
        assert energies[1] - energies[0] > 1e-6
    overlap = float(abs(wave[seed_index]) ** 2)
    assert overlap > 1e-10
    # Fix the unmeasured phase, then test an explicit coherent preparation and
    # its eraser. Measuring the control with orthogonal modes still attached
    # would erase the Ramsey interference.
    wave *= np.conj(wave[seed_index]) / abs(wave[seed_index])
    seed = np.zeros_like(wave)
    seed[seed_index] = 1.0
    difference = seed - wave
    difference /= np.linalg.norm(difference)

    def reflect(vector):
        return vector - 2 * difference * np.vdot(difference, vector)

    assert np.linalg.norm(reflect(seed) - wave) < 1e-11
    assert np.linalg.norm(reflect(wave) - seed) < 1e-11
    return float(energies[0]), overlap


def acquire(gap, rng, phase_radius):
    # Fix the simulator frequency to a published precision before drawing counts.
    simulated = round(gap, 10)
    previous = 0.0
    counts = []
    for t in EXPOSURES:
        phase = simulated * t
        x = int(rng.binomial(SHOTS, (1 + cos(phase)) / 2))
        y = int(rng.binomial(SHOTS, (1 + sin(phase)) / 2))
        raw = atan2(2 * y / SHOTS - 1, 2 * x / SHOTS - 1)
        winding = round((previous * t - raw) / (2 * pi))
        previous = (raw + 2 * pi * winding) / t
        assert abs(previous - simulated) * t < phase_radius
        counts.append([x, y])
    error = phase_radius / EXPOSURES[-1] + 5.1e-11
    return {
        "xy": counts,
        "gap_read": round(previous, 12),
        "gap_interval": [
            round(previous - error - 1e-12, 12),
            round(previous + error + 1e-12, 12),
        ],
    }


def run():
    formation, cycle, digest = apparatus()
    length = len(cycle)
    static = json.loads((HERE / "quark-spectroscopy.json").read_bytes())
    assert static["apparatus"]["formation"] == formation
    assert static["apparatus"]["cycle_from_inlet"] == cycle
    count_of_quadratures = 2 * N_SERIES * len(EXPOSURES)
    component_error = sqrt(2 * log(2 * count_of_quadratures / 0.01) / SHOTS)
    phase_radius = asin(sqrt(2) * component_error)
    # Each of the 12 positive seams has norm <=9, so |Delta E| <=108.
    assert length * 9 * EXPOSURES[0] + phase_radius < pi and 3 * phase_radius < pi
    rng = np.random.default_rng(SEED)
    control = acquire(0.0, rng, phase_radius)
    assert control["gap_interval"][0] < 0 < control["gap_interval"][1]
    lattice_step = 1 - cos(2 * pi / length)
    summaries = {}
    for name, colours, weak in (
        ("one_spectator", 1, 0),
        ("up_singlet", 3, 0),
        ("up_doublet", 3, 1),
        ("down_singlet", 3, 2),
    ):
        h, orbits, index = signed_states(length, colours, weak)
        levels = {j: spectrum(h, orbits, index, length, j) for j in (0, 1, -1)}
        e0 = levels[0][0]
        assert abs(e0 - static["panels"][name]["K0_line"]) < 6e-10
        assert abs(levels[1][0] - levels[-1][0]) < 1e-11
        assert abs(levels[1][1] - levels[-1][1]) < 1e-9
        measurements = {
            j: acquire(levels[j][0] - e0, rng, phase_radius) for j in (1, -1)
        }
        low, high = [
            sum(m["gap_interval"][i] for m in measurements.values()) / 2 for i in (0, 1)
        ]
        interval = (
            sorted([lattice_step / low, lattice_step / high])
            if low * high > 0
            else None
        )
        gap = (levels[1][0] + levels[-1][0]) / 2 - e0
        summaries[name] = {
            "lines_by_mode": {str(j): round(e, 11) for j, (e, _) in levels.items()},
            "source_projection_probability_by_mode": {
                str(j): round(p, 10) for j, (_, p) in levels.items()
            },
            "mean_gap_read": round(
                sum(m["gap_read"] for m in measurements.values()) / 2, 12
            ),
            "native_grid_inverse_dispersion": float(f"{lattice_step / gap:.7g}"),
            "inverse_dispersion_joint_99_interval": None
            if interval is None
            else [
                float(np.floor(interval[0] * 1e5) / 1e5),
                float(np.ceil(interval[1] * 1e5) / 1e5),
            ],
            "ramsey_by_mode": measurements,
        }
    assert abs(summaries["one_spectator"]["native_grid_inverse_dispersion"] - 1) < 1e-5
    order = ("one_spectator", "up_singlet", "up_doublet", "down_singlet")
    bands = [summaries[name]["inverse_dispersion_joint_99_interval"] for name in order]
    assert all(earlier[1] < later[0] for earlier, later in zip(bands, bands[1:]))
    up, down = summaries["up_singlet"], summaries["down_singlet"]
    relative = {
        "read_ratio": round(up["mean_gap_read"] / down["mean_gap_read"], 3),
        "joint_99_interval": [
            float(np.floor(1000 * bands[3][0] / bands[1][1]) / 1000),
            float(np.ceil(1000 * bands[3][1] / bands[1][0]) / 1000),
        ],
    }
    return {
        "apparatus": {
            "component_id": formation["component_id"],
            "partner": formation["partner_offset"],
            "cycle_from_inlet": cycle,
            "compact_geometry_sha256": digest,
        },
        "profiles": summaries,
        "singlet_down_over_up_inverse_dispersion": relative,
        "zero_phase_control": control,
        "exposures": EXPOSURES,
        "shots_per_quadrature_after_mode_preparation": SHOTS,
        "prng_seed": SEED,
        "simultaneous_99_phase_radius": round(phase_radius, 10),
        "mode_preparation": "On each Ramsey arm a supplied controlled reflection maps the same localized colour-determinant seed to the normalized lowest eigenmode in the chosen translation sector. The program checks this preparation and the inverse reflection on every mode. Apply the inverse after free flight to erase the mode label before reading the control in X or Y. Equal-arm zero-gap trials calibrate this complete protocol. Reported localized-seed overlaps are for an alternate projective filter. The coherent reader and ideal exposure through 2^25 native clock units are supplied simulation apparatus.",
        "detector": "Supplied coherent Ramsey control compares the lowest lines at K=0 and K=+/-2*pi/12 in the same assembly on independent prepared replicas. Read binary X/Y on the control after free exposure. The initial winding is unique from the operator bound 108, the first exposure 1/64, and the phase error. Doubling with three times the joint phase error below pi fixes each later winding. The reported interval includes 5.1e-11 for simulator frequency rounding.",
        "momentum_dictionary": "(1-cos(2*pi/12)) divided by the mean of the two opposite first-mode energy increments. This gives exactly 1 for a bare single spectator. A signed finite-grid inverse dispersion describes the whole prepared assembly in this chamber. Continuum curvature, quark rest mass, and a flavour tag are separate observables.",
        "paired_control": "Replacing the single weak upper of the up doublet by lower gives the down doublet. Global interchange maps the seed, every whole-stock swap, occupancy contrast, and translation identically. Its complete dispersion and seed overlaps therefore agree at every measured mode.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    receipt = json.dumps(run(), indent=2) + "\n"
    if args.verify:
        assert OUT.read_text() == receipt
    else:
        OUT.write_text(receipt)
