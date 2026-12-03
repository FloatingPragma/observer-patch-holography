"""Test both gap-transfer directions and cyclic work on the settled four-word source."""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import LOADS
from ...row_02.tagged_energy import transducer
from ....thermal_probes.work.work_probe import instrument
from ..overlap_meter import CORRELATED, FAIR, mean
from .compression import SEAM, WORD_ORDER, check, histories, word11_and_controls


RESULT = Path(__file__).with_name("bidirectional.json")
REPLICAS = 65536
SEED = 20261202217
STROBES = (1, 8, 32, 64)


def instrument_effects(joint):
    """Lift precisely the registered transposition to both states of the weight."""
    original, low, high = transducer()
    w0, w1 = sp.eye(2)[:, 0], sp.eye(2)[:, 1]
    # The two original addressed vectors denote vacancy/double and written singles.
    # Recover the original active block (material basis zero with empty weight and
    # eight two-single columns with full weight) after completing on both weight levels.
    left, right = sp.kronecker_product(high, w0), sp.kronecker_product(low, w1)
    exchange = sp.eye(18) - (left - right) * (left - right).H
    active = [0] + [2*j+1 for j in range(1,9)]
    check(exchange.extract(active, active) == original, "Bidirectional apparatus changed its active block")
    material_energy = high * high.H
    read_weight = sp.kronecker_product(sp.eye(9), w1*w1.H)
    total_energy = sp.kronecker_product(material_energy, sp.eye(2)) + read_weight
    check(exchange.H*exchange == sp.eye(18) and exchange.H*total_energy*exchange == total_energy,
          "Gap exchange breaks exact work balance")

    def rates(rho):
        check(sp.trace(rho) == 1, "Incomplete material preparation")
        probabilities = []
        for weight, target in ((w0, read_weight), (w1, sp.eye(18)-read_weight)):
            prepared = sp.kronecker_product(rho, weight*weight.H)
            probabilities.append(F(sp.trace(target*exchange*prepared*exchange.H)))
        return tuple(probabilities)

    collar = sp.Matrix([1,1])/sp.sqrt(2)
    two_local_stocks = sp.diag(sp.zeros(1), sp.kronecker_product(collar*collar.H, joint))
    source_rates = [(F(0),F(0))]*3 + [rates(two_local_stocks)]
    # For the first three words the total endpoint load is below two. The only
    # supported transposition has material load two at both ends of its stroke.
    check(all(sum(q)<2 for q in WORD_ORDER[:3]) and rates(low*low.H) == (0,1) and
          rates(high*high.H) == (1,0) and source_rates[-1] == (0,F(1,4)),
          "Ordinary controls or the two-birth source response changed")
    return source_rates


def repeated_contacts(rate, arm):
    """Repeated energy-conserving contacts with fresh independently prepared replicas."""
    up, down = rate
    check(up + down > 0, "The calibration gap is uncoupled")
    fixed = up/(up+down)
    stream = np.random.default_rng(np.random.SeedSequence([SEED, arm]))
    # Each binary count has a two-sided Hoeffding bound. Union over the four
    # contact populations, both preparations and four successive read windows.
    radius = sqrt(log(2 * 4 * 2 * len(STROBES) / .01) / (2*REPLICAS))
    series = []
    for initial in (0,1):
        clicks = np.full(REPLICAS, initial, dtype=np.bool_)
        for n in range(1, max(STROBES)+1):
            draw = stream.random(REPLICAS)
            clicks = np.where(clicks, draw >= float(down), draw < float(up))
            if n in STROBES:
                expected = fixed + (F(initial)-fixed)*(1-up-down)**n
                observed = int(clicks.sum())
                check(abs(observed/REPLICAS-float(expected)) <= radius, "Panel differs from the transition law")
                series.append({"initial": initial, "contacts": n, "excited": observed,
                               "predicted_fraction": float(expected)})
    return {"absorption_ground_to_full": str(up), "emission_full_to_ground": str(down),
            "stationary_excited_fraction": str(fixed), "one_contact_decay_factor": str(1-up-down),
            "replicas_per_input": REPLICAS, "simultaneous_99_percent_radius": radius, "readings": series}


def strain_basis(graph, records):
    """Coefficients of every sharp on-site and two-site elastic energy, before a gain is chosen."""
    def delta(words):
        weights = Counter()
        for sign, word in zip((1,-1,-1,1), words):
            weights[word] += sign
        return {word: coeff for word, coeff in weights.items() if coeff}
    n = len(graph)
    for i in range(n):
        check(not delta([history(i)[1] for history in records]), "A one-site marginal changed")
    census, enrolled = {}, 0
    for i, peers in enumerate(graph):
        for j in peers:
            if i >= j:
                continue
            bookings = [any(e[1] == j for e in h(i)[2]) for h in records]
            check(all(b == bookings[0] for b in bookings), "Booking mix differs with preparation")
            enrolled += bookings[0]
            terms = delta([tuple(h(k)[1] for k in (i,j)) for h in records])
            if terms:
                census[i,j] = terms
    check(census == {SEAM:{(0,0):1, (1,0):-1, (0,1):-1, (1,1):1}}, "Sharp strain census changed")
    return {"one_site_release_effects": 3*n, "two_site_release_effects_all_wires": 9*sum(map(len,graph))//2,
            "enrolled_wires": enrolled, "nonzero_edge": list(SEAM),
            "signed_coefficients_before_division_by_eight": {"".join(map(str,k)):v for k,v in census[SEAM].items()}}


def passivity(records):
    # The n-site identity sum_i (q_i-1)^2 / 2 = (n-Q)/2 + D follows by addition
    # of the three one-site values; D counts double-load sites. It holds on
    # every sharp eigenspace including the five different codes at q=1.
    for load in LOADS:
        check(F((load-1)**2,2) == F(1-load,2)+int(load==2), "Per-stock energy identity failed")
    site, bond = [], []
    for history, pair in zip(records, WORD_ORDER, strict=True):
        check(tuple(history(i)[1] for i in SEAM) == pair, "Source pair differs")
        energy = instrument(history, list(SEAM))
        site.append(F(energy(pair, "site"),2))
        bond.append(F(energy(pair, "bond"),2))
        check(max(pair) <= 1 and bond[-1] == 0, "Prepared sector does not attain its lower bound")
        # The crossed boundary environment is frozen at each copy. Check the
        # bond bound and Q-sector site minimum on the entire 49-stock pair.
        for loads in product(LOADS, repeat=2):
            check(energy(loads, "bond") >= 0 and F(energy(loads, "site"),2) >= F(2-sum(loads),2),
                  "Calibrated assignment violates its sector bound")
    summaries = [[str(mean(x, weights)) for weights in (FAIR,CORRELATED)] for x in (site,bond)]
    check(summaries == [["1/2","1/2"], ["0","0"]], "Resting energy expectations differ")
    return {"site_means_independent_correlated_in_gaps": summaries[0],
            "incident_bond_means_independent_correlated_in_gaps": summaries[1],
            "stock_columns_checked_per_frozen_exterior": len(LOADS)**2,
            "maximum_extractable_work_from_any_finite_number_of_prepared_pairs_in_gaps": 0,
            "domain": "Any cyclic operation conserving total material load, with restored auxiliaries, frozen exteriors, and a common nonnegative linear combination of the registered site and incident-bond energies."}


def run():
    source, graph, records = histories()
    joint, _, _, _, partners = word11_and_controls(records[-1])
    rates = instrument_effects(joint)
    populations = {}
    for name, weights in (("independent",FAIR),("three_quarters_agreement",CORRELATED)):
        populations[name] = tuple(mean([r[j] for r in rates],weights) for j in (0,1))
    # In the ordinary controls the active material levels have calibrated
    # ratio one high to three low. Add inactive spectator preparations at
    # two distinct proportions before consulting the equilibrium weight.
    for active in (F(1,2),F(1,4)):
        populations["ordinary_active_"+str(active)] = (active/4, 3*active/4)
    reports = {s:repeated_contacts(r,i) for i,(s,r) in enumerate(populations.items())}
    check(populations["independent"] == (0,F(1,16)) and
          populations["three_quarters_agreement"] == (0,F(3,32)), "Changed correlation response")
    return {"law":"Reciprocal Seam v3","sphere_level":1,"owners":len(graph),"source_reader":source["source_word_reader"],
            "native_sha256":source["input_sha256"], "seam":list(SEAM),"distinct_birth_partners":partners,
            "source_rates_00_01_10_11_up_then_down":[list(map(str,r)) for r in rates],
            "replica_stream_seed":SEED, "gap_contact_populations":reports,
            "cyclic_work":passivity(records), "sharp_strain_basis":strain_basis(graph,records)}


if __name__ == "__main__":
    options = argparse.ArgumentParser(description=__doc__)
    options.add_argument("--verify",action="store_true")
    args = options.parse_args()
    output = json.dumps(run(), indent=2, allow_nan=False)+"\n"
    if args.verify:
        check(output == RESULT.read_text(), "Two-way replay differs from receipt")
        print("Verified both gap directions, equilibrium populations, cyclic work bounds and sharp strain census")
    else:
        print(output,end="")
