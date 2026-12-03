"""Prepare a faithful colour reference using fresh recorded bond comparisons on a booked triangle."""
import argparse
from hashlib import sha256
from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy.stats import beta as beta_dist

HERE = Path(__file__).resolve().parent
DIRECT = HERE / "colour-binding.json"
OUT = HERE / "entropy-thermometer.json"
DIM = (10, 16, 1)  # symmetry sectors of three independent uniform colour preparations
ETA = 0.75
SHOTS = 1 << 21
CHUNK = 1 << 16
SEED = 2026120277
EDGES = ((0, 1), (1, 2), (0, 2))


def matrix_check():
    """Derive the symmetry multiplicities, sequential detector rule and direct octet comparator."""
    words = list(product(range(3), repeat=3))
    projs = []
    for a, b in EDGES:
        swap = np.zeros((27, 27))
        for i, word in enumerate(words):
            target = list(word)
            target[a], target[b] = target[b], target[a]
            swap[words.index(tuple(target)), i] = 1
        projs.append((np.eye(27) - swap) / 2)
    h = sum(projs)
    levels, eigen = np.linalg.eigh(h)
    for k, value in enumerate((0.0, 1.5, 3.0)):
        group = eigen[:, np.isclose(levels, value)]
        assert group.shape == (27, DIM[k])
        quiet = [group.T @ (np.eye(27) - p) @ group for p in projs]
        assert np.allclose(sum(quiet), (3 - value) * np.eye(DIM[k]))
        if k == 1:
            for j in range(3):
                for second in range(3):
                    assert np.allclose(quiet[j] @ quiet[second] @ quiet[j],
                                       (1.0 if j == second else 0.25) * quiet[j])
                assert np.isclose(np.trace(quiet[j]) / DIM[k], 0.5)
    octet = np.zeros(27)
    octet[words.index((0, 1, 0))] = 1/sqrt(2)
    octet[words.index((1, 0, 0))] = -1/sqrt(2)
    assert np.allclose(h @ octet, 1.5 * octet)
    return [float(np.round(octet @ p @ octet, 10)) for p in projs]


def trial_count(rng, centre, fixed, n):
    return np.full(n, centre) if fixed else rng.poisson(centre, n)


def compare_face(rng, centre, fixed):
    """Issue actual random comparison words; rejected shots never re-enter the ensemble."""
    issued = np.zeros(3, dtype=int)
    accepted = issued.copy()
    rejected_by_bond = issued.copy()
    draws = 0
    for _ in range(SHOTS // CHUNK):
        sector = rng.choice(3, CHUNK, p=np.array(DIM)/sum(DIM))
        issued += np.bincount(sector, minlength=3)
        appointments = trial_count(rng, centre, fixed, CHUNK)
        live = np.ones(CHUNK, dtype=bool)
        last = np.full(CHUNK, -1)
        for k in range(int(max(appointments))):
            selected = np.flatnonzero(live & (appointments > k))
            active = selected[rng.random(len(selected)) < ETA]
            bonds = rng.integers(3, size=len(active))
            kinds, previous = sector[active], last[active]
            quiet = np.where(kinds == 0, 1., np.where(kinds == 2, 0.,
                             np.where(previous < 0, .5, np.where(previous == bonds, 1., .25))))
            passed = rng.random(len(active)) < quiet
            draws += len(active)
            rejected_by_bond += np.bincount(bonds[~passed], minlength=3)
            last[active[passed]] = bonds[passed]
            live[active[~passed]] = False
        accepted += np.bincount(sector[live], minlength=3)
    assert sum(accepted) + sum(rejected_by_bond) == SHOTS
    return {"issued_by_colour_sector": issued.tolist(), "retained_by_colour_sector": accepted.tolist(),
            "first_nonquiet_by_bond": rejected_by_bond.tolist(), "actual_bond_readings": int(draws)}


def one_bond(rng, centre, fixed):
    """Calibrate beta on separately issued symmetric and antisymmetric pairs, with two dummy slots."""
    retained = 0
    for _ in range(SHOTS // CHUNK):
        booked = trial_count(rng, centre, fixed, CHUNK)
        retained += int(np.count_nonzero(rng.binomial(booked, ETA/3) == 0))
    return {"issued_per_control": SHOTS, "retained_symmetric": SHOTS, "retained_antisymmetric": retained}


def probability_band(hits, total, alpha):
    lo = 0.0 if hits == 0 else beta_dist.ppf(alpha/2, hits, total - hits + 1)
    hi = 1.0 if hits == total else beta_dist.ppf(1-alpha/2, hits + 1, total - hits)
    return float(lo), float(hi)


def read_energy(face, calibration, alpha):
    counts = face["retained_by_colour_sector"]
    # Empirical bin weights share the same common normalization. In their ratio it cancels.
    inverse_temperature = -log(calibration["retained_antisymmetric"] / SHOTS)
    q_lo, q_hi = probability_band(calibration["retained_antisymmetric"], SHOTS, alpha)
    temp_lo, temp_hi = -log(q_hi), -log(q_lo)
    lo, hi = probability_band(counts[0], SHOTS, alpha)
    result = []
    for j in (1, 2):
        p_lo, p_hi = probability_band(counts[j], SHOTS, alpha)
        lower = log(lo * DIM[j] / (p_hi * DIM[0])) / temp_hi
        upper = log(hi * DIM[j] / (p_lo * DIM[0])) / temp_lo
        prob_ratio = counts[0] / counts[j]
        # For preparations uniform on each sector: D_j=-log(p_j), S_j=log(dim_j).
        ds = log(DIM[j]/DIM[0])
        dd = log(prob_ratio)
        result.append({"sector": j, "delta_S_nats": round(ds, 8), "delta_D_nats": round(dd, 8),
                       "estimated_gap": round((ds+dd)/inverse_temperature, 8),
                       "simultaneous_99_percent_gap_band": [round(lower, 8), round(upper, 8)]})
    return {"inverse_temperature_by_separate_one_bond_meter": round(inverse_temperature, 8),
            "inverse_temperature_band": [round(temp_lo, 8), round(temp_hi, 8)], "contrast_to_symmetric": result}


def experiment():
    octet_prob = matrix_check()
    source = json.loads(DIRECT.read_bytes())["fixtures"][0]
    direct = source["readings"]
    direct_gap = direct["colour_singlet_triangle"]["measured_seam_sum"] - direct["three_red_triangle"]["measured_seam_sum"]
    streams = np.random.SeedSequence(SEED).spawn(9)
    panels = []
    for i, (centre, fixed) in enumerate(((2, False), (4, False), (6, False), (4, True))):
        face = compare_face(np.random.default_rng(streams[2*i]), centre, fixed)
        calibration = one_bond(np.random.default_rng(streams[2*i+1]), centre, fixed)
        panels.append({"issued": SHOTS, "appointment_count": "fixed" if fixed else "poisson", "centre": centre,
                       "comparison_records": face, "one_bond_control": calibration,
                       "entropy_meter": read_energy(face, calibration, 0.01/16)})
    shots_direct = 1 << 18
    octet_clicks = np.random.default_rng(streams[-1]).binomial(shots_direct, octet_prob).tolist()
    return {"seed": SEED, "quiet_comparison_offer_probability": ETA, "independent_preparation_dimensions": DIM,
            "sectors": ["symmetric_decuplet", "two_octets", "antisymmetric_singlet"],
            "scope": "Three one-load ports localized on one indexed triangle. Spatial hops held while comparing its three internal swaps. Trials are selected by physically measurable quiet outcomes. The holding supports, postselection and colour analyzer are commissioned.",
            "source_birth": source["birth"], "face": direct["colour_singlet_triangle"]["ports"],
            "direct_sha256": sha256(DIRECT.read_bytes()).hexdigest(),
            "independent_colour_binding_gap": round(direct_gap, 8), "direct_octet_pointer": {
                "replicas_per_bond": shots_direct, "antisymmetric_clicks": octet_clicks, "expected_frequencies": octet_prob,
                "measured_gap": round(sum(octet_clicks)/shots_direct, 8)},
            "simultaneous_coverage": "Bonferroni over four independent binomial marginal intervals per panel and four panels, each exact Clopper-Pearson conditional on issued independent shots. This yields at least 99% coverage of every displayed band.",
            "panels": panels}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    out = json.dumps(experiment(), separators=(",", ":"), allow_nan=False)
    if args.verify:
        if json.loads(out) != json.loads(OUT.read_bytes()):
            raise ValueError("Entropy thermometer receipts changed")
        print("Verified Poisson quiet-seam filters, independent thermometers, two recovered energies and a fixed-word control.")
    else:
        print(out)
