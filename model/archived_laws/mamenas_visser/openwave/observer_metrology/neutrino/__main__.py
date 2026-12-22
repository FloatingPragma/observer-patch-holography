"""Measure three charged-side endpoint curves on a finite calibrated Mamenas–Visser chart."""

import argparse
from functools import cache
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from math import factorial
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from model.experiments.mamenas_visser_family_measurements.charged_leptons.__main__ import (
    coin_at,
)
from model.experiments.mamenas_visser_family_measurements.neutrinos.__main__ import (
    tag_basis,
)
from model.experiments.mamenas_visser_family_measurements.neutrinos.mass import (
    __main__ as flight,
)


HERE = Path(__file__).resolve().parent
SIZE = 2048
K = 32
DT = 1 / 32
PARENT = 8
WINDOWS = (0.75, 1.25, 1.65, 2.05, 2.55)
TRAIN = WINDOWS[3]
SEEDS = (612173, 612179)
SHOTS = 2**26
OFFSETS = np.linspace(-0.06, 0.06, 257)
LOG = float(np.log(2 * 4096 / 0.01))
TAG_NAMES = ("A", "B", "C")
BOUND_EV = 0.45


@cache
def cube():
    triples = list(combinations_with_replacement(range(K + 1), 3))
    weights = [
        6
        // np.prod([factorial(row.count(i)) for i in set(row)])
        * 2 ** sum(v != 0 for v in row)
        for row in triples
    ]
    if sum(weights) != (2 * K + 1) ** 3:
        raise ArithmeticError("incomplete momentum cube")
    cosine = np.cos(4 * np.pi * np.array(triples) / SIZE).prod(axis=1)
    return cosine, np.asarray(weights) / sum(weights)


def energy(m, cosine):
    return np.arccos(np.clip(np.cos(2 * DT * m) * cosine, -1, 1)) / (2 * DT)


def analyser(energy_loss, window):
    # The charged energy is E0 minus a neutral eigenfrequency. Compare to a finite retarding bank.
    charged = PARENT - energy_loss
    thresholds = window + OFFSETS
    below_cut = np.searchsorted(thresholds, PARENT - charged - 1e-12, side="left")
    return (len(OFFSETS) - below_cut) / len(OFFSETS)


@cache
def pass_probability(m, window, routed=True):
    if not routed:
        return float(analyser(m, window))
    cosines, weights = cube()
    e = energy(m, cosines)
    if e.max() >= PARENT:
        raise ArithmeticError("charged-side reservoir exhausted")
    return float(weights @ analyser(e, window))


def prob_interval(n, N):
    p = n / N
    radius = np.sqrt(LOG / (2 * N))
    return [float(p), max(0.0, float(p - radius)), min(1.0, float(p + radius))]


def binomial(p, rng):
    return int(rng.binomial(SHOTS, float(np.clip(p, 0, 1))))


def mass_intervals(fits, codes):
    return np.array(
        [
            [fits[c]["fit_from_first_two"], *fits[c]["joint_mass_interval"]]
            for c in codes
        ]
    )


def weights_from_public(counts):
    return np.asarray([[prob_interval(k, sum(row)) for k in row] for row in counts])


def predict(masses, weights, cut):
    rates = np.array(
        [[pass_probability(row[i], cut) for i in (0, 2, 1)] for row in masses]
    )
    return np.sum(rates * weights, axis=0).tolist()


def base_gaps(masses):
    sq = masses**2
    return np.array(
        [[0, 0, 0]]
        + [[b[0] - sq[0, 0], b[1] - sq[0, 2], b[2] - sq[0, 1]] for b in sq[1:]]
    )


def pooled_at(base, gaps):
    return sum(pass_probability(float(np.sqrt(base + d)), TRAIN) for d in gaps) / 3


def inverse_pooled(target, gaps, direction):
    lo, hi = 0.0, 3.0
    if not pooled_at(hi, gaps) <= target <= pooled_at(lo, gaps):
        raise ValueError("unresolved endpoint within promised squared-offset interval")
    for _ in range(39):
        middle = (lo + hi) / 2
        if pooled_at(middle, gaps) > target:
            lo = middle
        else:
            hi = middle
    return hi if direction == "upper" else lo


def beta(masses, weights, scale):
    return (np.sqrt(np.sum(masses**2 * weights, axis=0)) * scale).tolist()


def acquire(coins, basis, cuts, rng):
    projected = {}
    for arm in ("emission", "conjugate", "A_B_exchanged", "onsite_only", "vertex_cut"):
        rows = {}
        for a, name in enumerate(TAG_NAMES):
            label = 1 - a if arm == "A_B_exchanged" and a < 2 else a
            u = basis.conj() if arm == "conjugate" else basis
            wi = abs(u[:, label]) ** 2
            rows[name] = {}
            for cut in cuts:
                fractions = [
                    pass_probability(m, cut, arm != "onsite_only") for m in coins
                ]
                chance = 0 if arm == "vertex_cut" else wi @ fractions
                rows[name][str(cut)] = binomial(chance, rng)
        projected[arm] = rows
    return projected


def analyse(rows, old, cal, codes, training_gaps):
    weights = weights_from_public(old["source_tag_to_guide_counts"]["ABC"])
    masses = mass_intervals(old["fits"], codes)
    counts = rows["emission"]
    n = sum(counts[tag][str(TRAIN)] for tag in TAG_NAMES)
    # The 3N launches are independent bounded indicators, with possibly different tag-wise means.
    fraction = prob_interval(n, 3 * SHOTS)
    box = [
        inverse_pooled(fraction[0], training_gaps[:, 0], "lower"),
        inverse_pooled(fraction[2], training_gaps[:, 2], "lower"),
        inverse_pooled(fraction[1], training_gaps[:, 1], "upper"),
    ]
    inferred = np.sqrt(np.asarray(box) + training_gaps)
    estimates = {}
    for a, tag in enumerate(TAG_NAMES):
        cells = {}
        for cut in WINDOWS:
            observed = prob_interval(counts[tag][str(cut)], SHOTS)
            flight_forecast = predict(masses, weights[a], cut)
            endpoint_forecast = predict(inferred, weights[a], cut)
            cells[str(cut)] = {
                "observed": observed,
                "flight_prediction": flight_forecast,
                "endpoint_prediction": endpoint_forecast,
            }
        estimates[tag] = {
            "windows": cells,
            "endpoint_mbeta_eV": beta(inferred, weights[a], cal),
            "flight_mbeta_eV": beta(masses, weights[a], cal),
        }
    return {"pooled_2p05": fraction, "squared_offset_chart": box, "flavours": estimates}


def read_flavour_fractions(standards, unknown, shots):
    # The feasible polytope includes every mixture admitted by both calibration windows.
    # Unknown weights are recovered entirely from charged-side counts.
    pure = np.array([[prob_interval(x, shots) for x in row] for row in standards])
    bins = np.array([prob_interval(x, shots) for x in unknown])
    A = np.vstack((pure[:2, :, 1], -pure[:2, :, 2]))
    rhs = np.r_[bins[:2, 2], -bins[:2, 1]]
    central = np.linalg.solve(
        np.vstack((pure[:2, :, 0], np.ones(3))), np.r_[bins[:2, 0], 1]
    )

    def extreme(f, maximize=False):
        fit = linprog(
            -f if maximize else f,
            A_ub=A,
            b_ub=rhs,
            A_eq=np.ones((1, 3)),
            b_eq=[1],
            bounds=(0, 1),
            method="highs",
        )
        if not fit.success:
            raise ValueError("inconsistent endpoint tag and pure standards")
        return float(f @ fit.x)

    weights = [
        [central[i], extreme(v), extreme(v, True)] for i, v in enumerate(np.eye(3))
    ]
    forecast = [
        float(central @ pure[2, :, 0]),
        extreme(pure[2, :, 1]),
        extreme(pure[2, :, 2], True),
    ]
    return {
        "weights": weights,
        "held_1p90_prediction": forecast,
        "held_1p90_reading": bins[2].tolist(),
    }


def mixing_meter(coins, seed):
    rng = np.random.default_rng(seed)
    shots = 2**36
    cuts = [0.90, 1.30, 1.90]
    p = np.array([[pass_probability(m, w) for m in coins] for w in cuts])
    pure = rng.binomial(shots, p).tolist()
    unknown = rng.binomial(shots, np.clip(p @ abs(tag_basis()) ** 2, 0, 1)).T.tolist()
    daya = [
        (1 - np.sqrt(1 - a)) / 2
        for a in (0.0851, 0.0851 - 3 * 0.0024, 0.0851 + 3 * 0.0024)
    ]
    return {
        "seed": seed,
        "shots": shots,
        "windows": cuts,
        "mass_standard_passes": pure,
        "tag_passes": dict(zip(TAG_NAMES, unknown, strict=True)),
        "inferences": {
            name: read_flavour_fractions(pure, row, shots)
            for name, row in zip(TAG_NAMES, unknown, strict=True)
        },
        "Daya_Bay_electron_third_weight_central_and_three_quoted_errors": daya,
        "Daya_Bay_source": "https://doi.org/10.1103/PhysRevLett.130.161802",
    }


def run():
    raw = flight.RECEIPT.read_bytes()
    source = json.loads(raw)
    groups = [
        [
            c
            for c, item in source["source_key_opened_after_dispersion_fit"].items()
            if item["spectrum"] == label
        ]
        for label in ("low", "shifted")
    ]
    basis = tag_basis()
    labs = []
    for index, (rng_seed, old) in enumerate(zip(SEEDS, source["labs"], strict=True)):
        rng = np.random.default_rng(rng_seed)
        scale = source["physical_comparison"]["readers"][index]["eV_per_chart_mass"]
        gaps = base_gaps(mass_intervals(old["fits"], groups[0]))
        lab = {
            "seed": rng_seed,
            "pilot_energies": {},
            "guide_codes": groups,
            "programs": {},
            "flight_gaps_21_31_with_0": gaps.tolist(),
            "solar_eV_per_chart_mass": scale,
        }
        for shift in (-0.09, -0.025, 0.0, 0.025, 0.09):
            key = str(shift)
            lab["pilot_energies"][key] = binomial(analyser(TRAIN + shift, TRAIN), rng)
        for label, codes in zip(("low", "shifted"), groups, strict=True):
            booked = [old["bookings"][c]["published_phi"] for c in codes]
            energies = []
            for phi in booked:
                unitary, _ = coin_at(float(np.sqrt(phi)), 0)
                phases = np.angle(np.linalg.eigvals(unitary))
                if np.max(abs(abs(phases) - max(phases))) > 1e-11:
                    raise ArithmeticError("onsite clock has unresolved branches")
                energies.append(float(max(phases) / DT))
            if label == "low":
                lab["independent_mixing_meter"] = mixing_meter(
                    energies, (735193, 735211)[index]
                )
            rows = acquire(energies, basis, WINDOWS, rng)
            lab["programs"][label] = {
                "booked_phi": booked,
                "endpoint_passes": rows,
                "analysis": analyse(rows, old, scale, codes, gaps),
            }
        labs.append(lab)
    return {
        "schema": "oph.mv.flavour-tagged-endpoint.v1",
        "flight_receipt_sha256": sha256(raw).hexdigest(),
        "shots_per_tag_window_arm": SHOTS,
        "charged_tag_labels": list(TAG_NAMES),
        "cuts_chart": list(WINDOWS),
        "near_mix_counts": "same-lab ordinary near-detector counts in the hashed flight receipt",
        "physical_reference": "solar splitting 7.537e-5 eV^2 with the NuFIT 6.1 interval",
        "KATRIN_90pct_upper_eV": BOUND_EV,
        "KATRIN_source": "https://doi.org/10.1126/science.adq9592",
        "labs": labs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    s = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    path = HERE / "results.json"
    if args.check:
        if s != path.read_text():
            raise SystemExit("Endpoint counts differ")
        print("Both charged-side endpoint banks and mass predictions reproduce.")
    else:
        path.write_text(s)


if __name__ == "__main__":
    main()
