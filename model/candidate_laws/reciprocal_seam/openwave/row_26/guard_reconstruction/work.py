"""Reconstruct resident energy and reversible dial work from the two guard readings."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
import json
from math import ceil, log, sqrt
from pathlib import Path

import numpy as np

from tools.strict_json import load as load_json
from ....electric import repair_terms, swap_term
from ...receipts import matches
from ..agreed_records.replay import GUARD, PRIVATE, MANIFESTS
from ..four_routes.guards import BIRTHS, SHARED, census, coarse_rule, load
from ..rim_capacity.acquire import KAPPA
from ..rim_capacity.marked_material import GREEN, RED, transfer
from .material import verified_material_receipt


HERE = Path(__file__).resolve().parent
SURVEY = HERE.parent / "rim_capacity" / "receipt.json"
STRESS = HERE.parent / "instrumented_survey" / "ordinary-stress.json"
OUTPUT = HERE / "work.json"
REFINEMENTS = ((0,), (1, 2, 3, 4, 5), (6,))
OUTCOMES = tuple(product((0, 1), repeat=2))  # squared load contrast, odd-swap bit


def require(condition, message):
    if not condition:
        raise ValueError(message)


def resident_spectrum(word, owners, bonds, schedule=SHARED, *, refinements=REFINEMENTS, exchanges=()):
    """Measure every incident bond after the primary book and any specified full exchanges."""
    sites = sorted({site for bond in bonds for site in bond})
    slots = [(sites.index(a), sites.index(b)) for a, b in bonds]
    # Each booked bond uses the outward reading of its first named endpoint.
    operations = [(bonds.index(bond), False) for bond in schedule]
    operations.extend((bonds.index(bond), True) for bond in exchanges)
    spectra = [Counter() for bond in bonds]
    for fine in product(*(refinements[level] for level in word)):
        stocks = dict(zip(owners, fine, strict=True))
        wave = {(tuple(stocks.get(site, 4) for site in sites), (0,) * len(bonds), ()): Q(1)}
        for edge, exchange in operations:
            i, j = slots[edge]
            after = Counter()
            for (record, flux, collars), amplitude in wave.items():
                incoming = record[i], record[j], flux[edge]
                terms = (swap_term(*incoming),) if exchange else repair_terms(*incoming)
                for term in terms:
                    next_record = list(record)
                    next_record[i], next_record[j] = term.left, term.right
                    next_flux = list(flux)
                    next_flux[edge] = term.flux
                    marks = collars if term.collar is None else (*collars, term.collar)
                    after[tuple(next_record), tuple(next_flux), marks] += amplitude * Q(term.amplitude)
            wave = after
        require(sum(a*a for a in wave.values()) == 1, "Incomplete coherent birth record")
        for edge, (i, j) in enumerate(slots):
            for (record, flux, marks), amplitude in wave.items():
                term = swap_term(record[i], record[j], flux[edge])
                swapped = list(record)
                swapped[i], swapped[j] = term.left, term.right
                transported = list(flux)
                transported[edge] = term.flux
                overlap = amplitude * wave.get((tuple(swapped), tuple(transported), marks), 0)
                odd = (amplitude**2 - overlap) / 2
                contrast = (load(record[i]) - load(record[j])) ** 2
                spectra[edge][contrast, 0] += amplitude**2 - odd
                spectra[edge][contrast, 1] += odd
    result = []
    for spectrum in spectra:
        require(set(spectrum) <= set(OUTCOMES) and min(spectrum.values()) >= 0,
                "Unregistered spectral outcome")
        result.append(tuple(spectrum[key] / sum(spectrum.values()) for key in OUTCOMES))
    return result


def meters(probabilities, bond_count):
    # One uniformly selected bond, its expectation scaled by the number of bonds. The projectors
    # need not commute on one copy. On each bond the squared contrast commutes
    # with exchange because reversing the stocks preserves the squared contrast.
    contrast = bond_count * sum(p * k for p, (k, _) in zip(probabilities, OUTCOMES, strict=True))
    odd = bond_count * sum(p * j for p, (_, j) in zip(probabilities, OUTCOMES, strict=True))
    return contrast, odd


def agreement_bounds(words, weights, owners, observed):
    """Sharp bounds for every prior with the same distribution of observed loads."""
    groups = defaultdict(list)
    for word, (signs, _) in words.items():
        key = tuple(word[owners.index(owner)] for owner in observed)
        groups[key].append((word, int(signs[0] == signs[1])))
    ends = []
    for choose in (min, max):
        agreed = Q(0)
        witness = {}
        for group in groups.values():
            mass = sum(weights[w] for w, _ in group)
            word, same = choose(group, key=lambda member: member[1])
            if mass:
                witness["".join(map(str, word))] = str(mass)
            agreed += mass * same
        ends.append({"agreement": str(agreed), "word_probabilities": witness})
    return ends


def forecast_energy(panel, half_width, counted, energy_error):
    """Predict an independent twelve-bond acquisition using only observed colour counts."""
    from .material import gain, invert

    gains = {receiver: gain(counts) for receiver, counts in panel["counts"].items()}
    interval = invert(gains, half_width)
    require(interval is not None, "Inconsistent guard readings")
    # 27/5 exchange units at N=0; the two guard marginals give N=(1+x)/6.
    endpoints = [Q(27, 5) + Q(81, 20)*(1+Q(str(x))) for x in interval]
    compatible = float(endpoints[0])-energy_error <= float(counted) <= float(endpoints[1])+energy_error
    return {"panel": panel["name"], "source_interval": interval,
            "energy_forecast": list(map(str, endpoints)), "count_compatible": compatible}


def measure():
    material, material_digest = verified_material_receipt()
    survey = load_json(SURVEY)
    source, words = census(SHARED, BIRTHS, coarse_rule())
    owners = source["owners"]
    require(survey["owners"] == owners and survey["manifests"] == MANIFESTS,
            "Different surveyed source")
    bonds = survey["resident_guard_bond_energy"]["guard_bonds"]
    surveyed = {tuple(r["opening"]): Q(r["all_six_bonds"])
                for r in survey["resident_guard_bond_energy"]["readings"]}
    require(set(surveyed) == set(words) and len({tuple(b) for b in bonds}) == 6
            and Counter(a for a, _ in bonds) == {GUARD: 3, PRIVATE: 3}, "Wrong resident bonds")
    weights = {w: Q(n, source["both_birth_weight"]) for w, (_, n) in words.items()}
    stress = load_json(STRESS)
    all_bonds = list(map(tuple, stress["incident_and_crossing_bonds"]))
    require(len(all_bonds) == len(set(all_bonds)) == 12 and stress["manifests"] == MANIFESTS
            and stress["source"] == owners, "Wrong twelve-bond survey")
    checked = {tuple(r["loads"]): Q(r["mean_energy"])
               for r in stress["paired_current_transfer"]["coarse_openings"]}
    spectra = {}
    # Read the held colour contrast at booked exposure two with both tag polarities.
    gain = [(transfer(q, RED, (0, 1))[-1] - transfer(q, GREEN, (0, 1))[-1]) / 2
            for q in range(7)]
    extreme, single = gain[0], sum(gain[1:6]) / 5
    require(abs(extreme - gain[6]) < 1e-13 and abs(single - extreme) > 0.1,
            "Ambiguous material calibration")
    rows = []
    for w in words:
        local = resident_spectrum(w, owners, all_bonds)
        spectrum = tuple(sum(col) / len(all_bonds) for col in zip(*local, strict=True))
        spectra[w] = spectrum
        six = [local[all_bonds.index(tuple(sorted(b)))] for b in bonds]
        six_contrast, six_odd = meters(tuple(sum(v)/6 for v in zip(*six, strict=True)), 6)
        contrast, odd = meters(spectrum, len(all_bonds))
        energy = KAPPA * contrast + odd
        require(KAPPA*six_contrast + six_odd == surveyed[w] and energy == checked[w],
                "Disagreement with the six- or twelve-bond energy measurement")
        received = [sum(gain[q] for q in REFINEMENTS[w[owners.index(g)]])
                    / len(REFINEMENTS[w[owners.index(g)]]) for g in (GUARD, PRIVATE)]
        extremes = sum((y - single) / (extreme - single) for y in received)
        require(abs(3 * extremes - float(contrast)) < 1e-13
                and abs(27 / 5 + 3 * extremes / 10 - float(odd)) < 1e-13,
                "The colour prediction missed the resident spectral meter")
        rows.append({"opening": "".join(map(str, w)), "bond_record_law": list(map(str, spectrum)),
                     "summed_load_contrast": str(contrast), "summed_odd_probability": str(odd),
                     "energy": str(energy)})

    guard_pair = (GUARD, PRIVATE)
    bounds = agreement_bounds(words, weights, owners, guard_pair)
    extra = sorted(set(owners) - set(guard_pair))
    for size in range(len(extra) + 1):
        resolving = []
        for added in combinations(extra, size):
            low, high = agreement_bounds(words, weights, owners, (*guard_pair, *added))
            if low["agreement"] == high["agreement"]:
                resolving.append(added)
        if resolving:
            break
    require([end["agreement"] for end in bounds] == ["1/11", "1"] and size == 2,
            "Different ambiguity or minimum set of reports")

    banks = []
    totals = Counter()
    for signs, weight in words.values():
        totals[signs[0] == signs[1]] += weight
    shots = 2**27
    for i, x in enumerate((Q(6, 11), Q(25, 44), Q(7, 8))):
        mixture = [Q(0) for _ in OUTCOMES]
        for word, (signs, weight) in words.items():
            same = signs[0] == signs[1]
            p = (x if same else 1 - x) * Q(weight, totals[same])
            for j, q in enumerate(spectra[word]):
                mixture[j] += p * q
        contrast, odd = meters(mixture, len(all_bonds))
        # +/- 1/16 changes the strength of the commuting components. Each
        # eigenrecord follows its own level and a reverse setting undoes the work.
        slopes = {"fixed": (0, 0), "load": (1, 0), "exchange": (0, 1),
                  "together": (1, 1), "double": (2, 2)}
        baseline = KAPPA * contrast + odd
        dial = {}
        for name, (a, b) in slopes.items():
            derivative = a * KAPPA * contrast + b * odd
            changes = [len(all_bonds) * sum(p * step * (a*KAPPA*k + b*j)
                               for p, (k, j) in zip(mixture, OUTCOMES, strict=True))
                       for step in (Q(-1, 16), Q(1, 16))]
            require(changes == [-derivative / 16, derivative / 16], "Work lost on reversal")
            dial[name] = {"work_at_minus_and_plus": list(map(str, changes)),
                          "energy_minus_dial_derivative": str(baseline - derivative)}
        counts = np.random.default_rng(260604+i).multinomial(shots, list(map(float, mixture)))
        measured = Q(len(all_bonds), shots) * sum(int(n) * (KAPPA*k + j)
                                     for n, (k, j) in zip(counts, OUTCOMES, strict=True))
        require(contrast == (1+x)/2 and odd == Q(27, 5) + (1+x)/20, "Wrong held response")
        banks.append({"input_agreement": str(x), "spectral_law": list(map(str, mixture)),
                      "seed": 260604+i, "counts": counts.tolist(), "counted_energy": str(measured),
                      "energy": str(baseline), "coupling_dials": dial})
    # Hoeffding, union over the independent energy banks.
    radius = len(all_bonds) * (KAPPA+1) * sqrt(log(2*len(banks)/0.01)/(2*shots))
    require(all(abs(float(Q(b["counted_energy"]) - Q(b["energy"]))) < radius for b in banks),
            "One or more held energy counts missed the simultaneous forecast")
    panels = {p["name"]: p for p in material["panels"]}
    forecasts = []
    for name, bank in zip(("ordinary", "held", "high_agreement"), banks, strict=True):
        forecasts.append(forecast_energy(panels[name], panels[name]["gain_half_width"],
                                         Q(bank["counted_energy"]), radius))
    wrong = forecast_energy(panels["ordinary"], panels["ordinary"]["gain_half_width"],
                            Q(banks[1]["counted_energy"]), radius)
    require(all(f["count_compatible"] for f in forecasts) and not wrong["count_compatible"],
            "Held energy discrimination failed")
    return {"survey_sha256": sha256(SURVEY.read_bytes()).hexdigest(),
            "stress_sha256": sha256(STRESS.read_bytes()).hexdigest(),
            "material_receipt_sha256": material_digest,
            "manifests": MANIFESTS, "guard_bonds": bonds, "all_incident_bonds": all_bonds,
            "bond_outcomes": OUTCOMES,
            "openings": rows, "sharp_agreement_bounds_at_ordinary_joint_guard_law": bounds,
            "minimal_additional_owner_sets": resolving, "energy_banks": banks,
            "trials_per_energy_bank": shots, "colour_predictions": forecasts,
            "ordinary_colour_forecast_on_held_energy": wrong,
            "simultaneous_99_percent_energy_half_width": ceil(radius * 1e12) / 1e12}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure()
    if args.verify:
        require(matches(OUTPUT, result), "Different guard-energy acquisition")
        print("Verified twelve source words, extremal priors and the independent work readings.")
    else:
        print(json.dumps(result, indent=2))
