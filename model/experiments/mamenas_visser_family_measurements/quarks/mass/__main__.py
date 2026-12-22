"""Recover energy combinations from joint work-meter and colour-detector counts."""

import argparse
from functools import lru_cache
from itertools import permutations, product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.special import betaincinv

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser.__main__ import overlap_records
from model.experiments.mamenas_visser_defect_catalogue.particle_search.colour_and_nucleons import (
    AXES,
)
from ..__main__ import CLOCK, SHIFT, TEMPLATES

HERE = Path(__file__).resolve().parent
SEED = 935107
SHOTS = 8192
REFERENCE_SHOTS = 2**20
TICKS = 5
GRID = tuple(range(1, 27))
COUPLING = 0.16
DIALS = tuple("ABCDEF")
# Anonymous source construction, unavailable to the count-only reader.
SOURCE_COSTS = ((2, 6, 11, 3, 5, 9), (4, 9, 12, 2, 7, 10))
INTERACTING = (2, 4)
SHIFTED_COST = 3
SEAMS = ((0, 1), (3, 4))
TRACE = TEMPLATES[0].ravel()
TRACE_DENSITY = np.outer(TRACE, TRACE)
VACUA = np.eye(9)[[1, 5, 6]]
MATERIAL = VACUA.T @ VACUA / 3
DEPHASED = np.diag(np.diag(TRACE_DENSITY))
# 36 additive, 4 native, 1 contact, 1 dephased and 1 opposite-offset scan.
# Each lab also measures four bookings and two reference-meter quadratures.
COMPARISONS = 2 * (43 * len(GRID) * 2 + 4 + 2)
ALPHA = 0.01 / COMPARISONS


def tag(i):
    return int(i < 3)


def label(i, j):
    return DIALS[i] + DIALS[j]


def local_frames(sectors, bookings):
    turns = []
    for seam, b, bank in zip(SEAMS, sectors, bookings, strict=True):
        ops = law.seam_kraus(seam, np.sqrt(bank["phi_estimate"]))
        block = slice(3 * b, 3 * b + 3)
        turns.append(ops[b][block, block])
    return turns


def colour_readers(turns, axes):
    """Four basis comparisons on the two actual terminal station frames."""
    active, partner = (np.linalg.matrix_power(r, TICKS) for r in turns)
    frame = np.kron(active, partner)
    terminal = [
        frame @ rho @ frame.conj().T for rho in (MATERIAL, TRACE_DENSITY, DEPHASED)
    ]
    equal_per_basis = []
    for basis in axes:
        left, right = active @ basis, partner @ basis.conj()
        eq = sum(
            np.outer(v, v.conj())
            for v in (np.kron(left[:, j], right[:, j]) for j in range(3))
        )
        equal_per_basis.append([float(np.trace(eq @ rho).real) for rho in terminal])
    return np.clip(np.array(equal_per_basis), 0, 1)


@lru_cache(maxsize=None)
def work_transfer(tuning, gap):
    # Excited work meter with reference material, depleted meter with formed singlet.
    hamiltonian = np.array([[tuning, COUPLING], [COUPLING, gap]])
    amplitude = expm(-1j * TICKS * hamiltonian)
    if not np.allclose(amplitude.conj().T @ amplitude, np.eye(2), atol=5e-13, rtol=0):
        raise ArithmeticError("Work coupling is not unitary")
    return float(abs(amplitude[1, 0]) ** 2)


def collect(gap, equal, rng, *, powered=True, dephased=False):
    records = []
    for tuning in GRID:
        settled = work_transfer(tuning, gap) if powered else 0.0
        empty = equal[:, 0]
        filled = equal[:, 2 if dephased else 1]
        probabilities = np.column_stack(
            (
                (1 - settled) * (1 - empty),
                (1 - settled) * empty,
                settled * (1 - filled),
                settled * filled,
            )
        )
        draws = []
        for p in probabilities:
            if not np.isclose(p.sum(), 1, rtol=0, atol=2e-12):
                raise ValueError("Incomplete instrument")
            p = np.round(p, 13)
            draws.append(rng.multinomial(SHOTS, p / p.sum()).tolist())
        records.append(draws)
    return records


def decode(records):
    """Treat frequency, agreement and work-meter readings as the only inputs."""
    x = np.asarray(records)
    if (
        x.shape != (len(GRID), 4, 4)
        or (x < 0).any()
        or not (x.sum(axis=2) == SHOTS).all()
    ):
        raise ValueError("Incomplete tagged work record")
    hits = (x[:, :, 2] + x[:, :, 3]).sum(axis=1)
    n = 4 * SHOTS
    spent = hits / n
    weight = ((4 * x[:, :, 3]).sum(axis=1) / (4 * SHOTS) - spent) / 3
    # Average of (4*equal-1)*spent/3 ranges across 4/3 for each single trial.
    r = np.sqrt(np.log(2 / ALPHA) / (2 * 4 * SHOTS))
    wlo, whi = np.maximum(0, weight - 4 * r / 3), np.minimum(1, weight + 4 * r / 3)
    # The meter marginal is independent of the local detector basis, so the
    # pooled work count is binomial. These are exact Clopper-Pearson bounds.
    slo, shi = np.zeros_like(spent), np.ones_like(spent)
    pos, below = hits > 0, hits < n
    slo[pos] = betaincinv(hits[pos], n - hits[pos] + 1, ALPHA / 2)
    shi[below] = betaincinv(hits[below] + 1, n - hits[below], 1 - ALPHA / 2)
    whi = np.minimum(whi, shi)
    # One predeclared decision threshold lies between the on- and off-grid bounds.
    peaks = [GRID[n] for n in np.flatnonzero(wlo > 0.30)]
    meter_peaks = [GRID[n] for n in np.flatnonzero(slo > 0.30)]
    k = int(np.argmax(spent))
    return {
        "joint_colour_lines": peaks,
        "meter_lines": meter_peaks,
        "maximum_joint_upper": float(whi.max()),
        "peak_tuning": GRID[k],
        "spent_fraction": float(spent[k]),
        "spent_interval": [float(slo[k]), float(shi[k])],
        "joint_fraction": float(weight[k]),
        "joint_interval": [float(wlo[k]), float(whi[k])],
        "conditional_colour_fidelity_interval": [
            float(wlo[k] / shi[k]),
            min(1.0, float(whi[k] / slo[k])),
        ]
        if slo[k] > 0
        else None,
        "continuous_gap_radius": float(2 * COUPLING * np.sqrt(1 / slo[k] - 1))
        if slo[k] > 0
        else None,
    }


def packet(gap, equal, rng, **kwargs):
    raw = collect(gap, equal, rng, **kwargs)
    return {"bins": raw, "readout": decode(raw)}


def recover(training):
    """Represent the identifiable combinations by one baseline and two sets of differences."""
    anchor = training["AA"]
    dq = {v: training[v + "A"] - anchor for v in DIALS}
    da = {v: training["A" + v] - anchor for v in DIALS}
    return {
        "baseline": anchor,
        "probe_differences": dq,
        "conjugate_differences": da,
        "predicted_held": {
            i + j: anchor + dq[i] + da[j] for i, j in product(DIALS[1:], repeat=2)
        },
    }


def energy_design():
    incidence = np.zeros((36, 12), int)
    for row, (i, j) in enumerate(product(range(6), repeat=2)):
        incidence[row, i] = 1
        incidence[row, 6 + j] = 1
    return incidence


def meter_reference(rng):
    """One manufactured meter unit timed by one accepted tick, read in quadrature."""
    plus = np.array([1, 1]) / np.sqrt(2)
    y = np.array([1, -1j]) / np.sqrt(2)
    evolved = expm(-1j * np.diag([0.0, 1.0])) @ plus
    counts = [
        int(rng.binomial(REFERENCE_SHOTS, abs(np.vdot(v, evolved)) ** 2))
        for v in (plus, y)
    ]
    cosine, sine = 2 * np.array(counts) / REFERENCE_SHOTS - 1
    angle = float(np.arctan2(sine, cosine))
    component_radius = 2 * np.sqrt(np.log(2 / ALPHA) / (2 * REFERENCE_SHOTS))
    radius = np.arcsin(np.sqrt(2) * component_radius)
    return {
        "tick_count": 1,
        "shots_per_axis": REFERENCE_SHOTS,
        "plus_hits_xy": counts,
        "radians_per_unit_per_tick": angle,
        "interval": [float(angle - radius), float(angle + radius)],
    }


def compare_conjugate_lines(arms):
    """Test pairwise equality of putative conjugate lines under all tag-preserving matches."""
    measured = {k: v["readout"] for k, v in arms.items()}
    if any(len(v["joint_colour_lines"]) != 1 for v in measured.values()):
        return {"decision": "incomplete singlet spectrum"}

    def gap(key):
        return measured[key]["joint_colour_lines"][0]

    def radius(key):
        return measured[key]["continuous_gap_radius"]

    mismatches = []
    for up, down in product(permutations(DIALS[:3]), permutations(DIALS[3:])):
        pairing = dict(zip(DIALS, up + down, strict=True))
        mirrors = [
            (i + pairing[j], j + pairing[i])
            for c, i in enumerate(DIALS)
            for j in DIALS[c + 1 :]
        ]
        largest = max(abs(gap(x) - gap(y)) for x, y in mirrors)
        lower = max(abs(gap(x) - gap(y)) - radius(x) - radius(y) for x, y in mirrors)
        mismatches.append((largest, lower))
    direct = ("BD", "DB")
    delta = gap(direct[1]) - gap(direct[0])
    allowance = sum(radius(k) for k in direct)
    return {
        "direct_held_labels": list(direct),
        "direct_grid_lines": [gap(k) for k in direct],
        "direct_continuous_difference_interval": [delta - allowance, delta + allowance],
        "sector_preserving_pairings": len(mismatches),
        "minimum_over_pairings_of_maximum_grid_mismatch": min(x for x, _ in mismatches),
        "simultaneous_lower_bound_on_that_minimax": max(
            0, min(y for _, y in mismatches)
        ),
    }


def held_line_ratio(arms, fit):
    label = "CE"
    anchor = arms["AA"]["readout"]
    held = arms[label]["readout"]
    if len(held["joint_colour_lines"]) != 1:
        return {"decision": "unresolved held line"}
    x, y = held["joint_colour_lines"][0], anchor["joint_colour_lines"][0]
    dx, dy = held["continuous_gap_radius"], anchor["continuous_gap_radius"]
    return {
        "numerator": label,
        "denominator": "AA",
        "prediction_from_training": fit["predicted_held"][label] / fit["baseline"],
        "grid_ratio": x / y,
        "continuous_interval": [(x - dx) / (y + dy), (x + dx) / (y - dy)],
    }


def phase_invariance(bank):
    """Rephase each native outcome independently on a coherently populated two-port input."""
    rng = np.random.default_rng(73951)
    v = rng.normal(size=36) + 1j * rng.normal(size=36)
    v /= np.linalg.norm(v)
    density = np.outer(v, v.conj())
    operators = law.pair_kraus(law.seam_kraus(SEAMS[0], np.sqrt(bank["phi_estimate"])))
    error = 0.0
    # These are integer shifts of the two independently prepared meter arms.
    offsets = SOURCE_COSTS
    for m, a in product(*offsets):
        for idx, op in enumerate(operators):
            b, c = divmod(idx, 2)
            theta = (0.31 if b else -0.27) * m + (0.17 if c else -0.21) * a
            shifted = np.exp(-1j * theta) * op
            actual = shifted @ density @ shifted.conj().T
            reference = op @ density @ op.conj().T
            error = max(error, float(np.linalg.norm(actual - reference)))
    return {
        "tested_labels": 36,
        "seam_outcomes_per_label": 4,
        "maximum_branch_difference_rounded_up": float(np.ceil(error * 1e15) / 1e15),
    }


def lab(seed, clock, frame):
    rng = np.random.default_rng(seed)
    accepted = clock["traveller_accepted_bits"]
    stop = int(np.flatnonzero(accepted)[TICKS - 1]) + 1
    bookings = [
        overlap_records(law.SECTORS[0] / 3, law.SECTORS[1] / 3, rng, 2**18, alpha=ALPHA)
        for _ in SEAMS
    ]
    blank = [
        overlap_records(law.SECTORS[0] / 3, law.SECTORS[0] / 3, rng, 2**18, alpha=ALPHA)
        for _ in SEAMS
    ]
    equal = {
        sectors: colour_readers(
            local_frames(sectors, bookings), [frame @ b for b in AXES]
        )
        for sectors in product((0, 1), repeat=2)
    }
    arms = {}
    # The source builder is separate from the blind decoder. Build and shuffle
    # the public channel identifiers before opening any held entries.
    for n in rng.permutation(36):
        i, j = divmod(int(n), 6)
        gap = SOURCE_COSTS[0][i] + SOURCE_COSTS[1][j]
        arms[label(i, j)] = packet(gap, equal[(tag(i), 1 - tag(j))], rng)
    native = {
        str(s) + str(t): packet(0, p, rng, powered=False) for (s, t), p in equal.items()
    }
    i, j = INTERACTING
    nominal = SOURCE_COSTS[0][i] + SOURCE_COSTS[1][j]
    matched = equal[(tag(i), 1 - tag(j))]
    interaction = packet(nominal + SHIFTED_COST, matched, rng)
    unread = packet(nominal, matched, rng, dephased=True)
    offset = packet((SOURCE_COSTS[0][i] + 1) + (SOURCE_COSTS[1][j] - 1), matched, rng)
    training = {}
    for pair in arms:
        if not pair.startswith("A") and not pair.endswith("A"):
            continue
        found = arms[pair]["readout"]["joint_colour_lines"]
        if len(found) != 1:
            raise ArithmeticError("Training bank does not resolve a unique line")
        training[pair] = found[0]
    fit = recover(training)
    residual = {}
    for pair, predicted in fit["predicted_held"].items():
        found = arms[pair]["readout"]["joint_colour_lines"]
        residual[pair] = found[0] - predicted if len(found) == 1 else None
    return {
        "clock_seed": clock["interval_echo_seed"],
        "published_prefix": accepted[:stop],
        "bookings": bookings,
        "host_bookings": blank,
        "total_booked_squared_contrast": float(
            TICKS * sum(b["phi_estimate"] for b in bookings)
        ),
        "rephased_native_branches": phase_invariance(bookings[0]),
        "additive": dict(sorted(arms.items())),
        "native_without_work_coupling": native,
        "blind_fit": fit,
        "monitored_held_residuals": residual,
        "contact_channel": label(i, j),
        "contact_control": interaction,
        "dephased_after_transfer": unread,
        "opposite_offset_control": offset,
        "unit_meter_reference": meter_reference(rng),
        "putative_conjugate_line_comparison": compare_conjugate_lines(arms),
        "held_line_ratio": held_line_ratio(arms, fit),
    }


def run():
    clocks = json.loads(CLOCK.read_bytes())["specimens"]
    seeds = np.random.SeedSequence(SEED).spawn(2)
    frames = [np.eye(3), np.diag([1, 1j, -1]) @ SHIFT]
    design = energy_design()
    return {
        "schema": "oph.mv.quark_colour_work_meter.v1",
        "source_seed": SEED,
        "shots_per_tuning_and_basis": SHOTS,
        "units": "meter energy spacings; one registered metrology tick is the time unit; hbar=1",
        "tuning_grid": list(GRID),
        "accepted_ticks": TICKS,
        "coupling": COUPLING,
        "work_colour_outcomes": [
            "meter charged, unequal",
            "meter charged, equal",
            "meter depleted, unequal",
            "meter depleted, equal",
        ],
        "fit_domain": "separable reference material to a prepared trace singlet under the supplied occupation-changing coupling",
        "simultaneous_confidence": 0.99,
        "bounds_family_size": COMPARISONS,
        "incidence_rank": int(np.linalg.matrix_rank(design)),
        "null_direction": [1] * 6 + [-1] * 6,
        "sector_tags_ABCDEF": [tag(i) for i in range(6)],
        "labs": [lab(s, c, f) for s, c, f in zip(seeds, clocks, frames, strict=True)],
        "source_key_after_decoding": {
            "dial_probe": list(SOURCE_COSTS[0]),
            "dial_conjugate": list(SOURCE_COSTS[1]),
            "contact_shift": SHIFTED_COST,
            "opposite_cost_offset": 1,
        },
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--record", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = p.parse_args()
    # Keep the complete integer detector arrays compact.
    data = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    path = HERE / "results.json"
    if args.check:
        if data != path.read_text():
            raise SystemExit("Work spectrum differs from the receipt")
        print("Quark singlet work-meter replay matched.")
    elif args.record:
        path.write_text(data)
    else:
        print(data, end="")


if __name__ == "__main__":
    main()
