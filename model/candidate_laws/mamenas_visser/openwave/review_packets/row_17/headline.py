"""Repeat the exit experiment by summing integer site-word weights, without postselection."""
import argparse
import json
import math
import random
from itertools import accumulate
from bisect import bisect_right
from fractions import Fraction as F
from pathlib import Path

if __package__:
    from .ring import gap, ring
else:
    from ring import gap, ring

HERE = Path(__file__).resolve().parent


def kernel(path, interchange):
    words, permutations = ring(path)
    labels = [gap(w, len(path)) for w in words]
    num, den = interchange.as_integer_ratio()
    rows = []
    for start in range(max(labels) + 1):
        counts = [int(label == start) for label in labels]
        total = sum(counts) * den ** len(permutations)
        for perm in permutations:
            counts = [(den - num) * a + num * counts[j] for a, j in zip(counts, perm)]
        row = [F(sum(v for v, label in zip(counts, labels) if label == end), total)
               for end in range(max(labels) + 1)]
        assert sum(row) == 1
        rows.append(row)
    return rows


def orbit(word, n):
    # The full cycle commutes with dimer translations and the reflection i -> 1-i.
    return min(tuple(sorted(((k+z)%n,(k+w)%n))) for k in range(0,n,2)
               for z,w in (word,(1-word[0],1-word[1])))


def first_passage_mean(q):
    n = len(q)
    a = [[int(i==j)-q[i][j] for j in range(n)]+[F(1)] for i in range(n)]
    for j in range(n):
        k = next(k for k in range(j,n) if a[k][j])
        a[j],a[k] = a[k],a[j]
        a[j] = [x/a[j][j] for x in a[j]]
        for k in range(n):
            if k != j:
                a[k] = [x-a[k][j]*y for x,y in zip(a[k],a[j])]
    return a[0][-1]


def release(path, interchange):
    words, permutations = ring(path)
    labels = [orbit(w,len(path)) for w in words]
    states = sorted(set(labels),key=lambda w:(gap(w,len(path)),w))
    group = {w:i for i,w in enumerate(states)}
    ncore = sum(gap(w,len(path))<2 for w in states)
    num,den = interchange.as_integer_ratio()
    full = []
    for w in states:
        counts = [int(site==w) for site in words]
        for p in permutations:
            counts = [(den-num)*x+num*counts[j] for x,j in zip(counts,p)]
        row = [0]*len(states)
        for label,count in zip(labels,counts):
            row[group[label]] += count
        full.append([F(x,den**len(permutations)) for x in row])
    q = [row[:ncore] for row in full[:ncore]]
    exit_rates = [1-sum(row) for row in q]
    core = [F(1)]+[F(0)]*(ncore-1)
    first = []
    for _ in range(6):
        first.append(sum(x*y for x,y in zip(core,exit_rates)))
        core = [sum(x*y for x,y in zip(core,col)) for col in zip(*q)]
    assert sum(first)+sum(core)==1
    if interchange:
        assert all(own + sum(x*y for x,y in zip(row,exit_rates)) > 0
                   for own,row in zip(exit_rates,q))
    recapture = sum(full[0][j]*sum(full[j][:ncore]) for j in range(ncore,len(states)))
    return {"single_sweep_gap_rows_from_uniform_launch":[[str(x) for x in r] for r in kernel(path,interchange)],
            "core_orbit_representatives":list(map(list,states[:ncore])), "core_orbit_kernel":[[str(x) for x in r] for r in q],
            "exit_after_one_then_back_inside_at_two":str(recapture),
            "first_exit_cycles_1_to_6":list(map(str,first)), "still_inside_at_6":str(sum(core)),
            "eventual_exit":str(int(bool(interchange))),
            "mean_cycles_from_compact":str(first_passage_mean(q)) if interchange else "infinite"}


def raw_colour_change(coords):
    # The two-negative-like setting is idle. A live cross minus otherwise books sqrt(2).
    u, v = coords
    cross = [u[(i+1)%3]*v[(i+2)%3] - u[(i+2)%3]*v[(i+1)%3] for i in range(3)]
    turn = [-math.pi/5*(math.sqrt(2)*(x+y)/4 + z/4) for x,y,z in zip(u,v,cross)]
    angle = math.hypot(*turn)
    diagonals = [math.cos(angle) + (1-math.cos(angle))*(x/angle)**2 for x in turn]
    return (1-(7/48)**2)*(2-diagonals[1]**2-diagonals[2]**2)/12


def separation_test(inputs):
    masses = inputs["AME2020_MeV_value_standard_uncertainty"]
    anchor, anchor_sigma = masses["2H_Sn"]
    logs = {m:math.log(top/split) for m,(top,split) in inputs["alternating_compound_and_best_split"].items()}
    rows = {}
    for target, m in (("3H_Sn","3"),("3He_Sp","3"),("4He_Sp","4"),("4He_Sn","4")):
        ratio = logs[m]/logs["2"]
        measured, measured_sigma = masses[target]
        pred = anchor*ratio
        # Conservative absolute combination of published standard errors. Spectral
        # input rounding at 1e-11 in each amplitude contributes < 5e-10 MeV here.
        rows[target] = {"forecast_MeV":round(pred,9), "observed_MeV":measured,
                        "deficit_MeV":round(measured-pred,9),
                        "conservative_one_sigma_plus_rounding_MeV":round(abs(ratio)*anchor_sigma + measured_sigma + 5e-10,12)}
    return rows


def calculate(inputs, changed):
    result = {}
    for name, path in inputs["cycles"].items():
        p = F(1,4) if changed else F(1,2)
        result[name] = {"both_signs": release(path,p),
                        "partly_resolving": release(path,F(1,4)),
                        "fresh_stock": release(path,F(0))}
    draws = {}
    for seed in (172513,172561):
        rng = random.Random(seed)
        lab = {}
        for service, receipt in result["cell"].items():
            rates = list(map(F,receipt["first_exit_cycles_1_to_6"]+[receipt["still_inside_at_6"]]))
            edges = list(map(float,accumulate(rates)))
            counts = [0]*len(rates)
            for _ in range(65536):
                counts[bisect_right(edges,rng.random())]+=1
            lab[service] = counts
        draws[str(seed)] = lab
    result["simulated_banks"] = {"hits_at_1_through_6_then_still_inside":draws,
        "shots_per_service":65536,"simultaneous_99pct_half_width":round(math.sqrt(math.log(2*42/.01)/(2*65536)),12)}
    result["raw_colour_census_change_first_contact"] = round(raw_colour_change(inputs["first_contact_vectors"]), 12)
    result["echo_colour_census_change_first_contact"] = 0
    result["log_attenuation_AME2020_test"] = separation_test(inputs)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    parser.add_argument("--mutate", action="store_true", help="weaken the live sign comparison")
    args = parser.parse_args()
    records = calculate(json.loads((HERE/"INPUT.json").read_text()), args.mutate)
    if args.emit:
        print(json.dumps(records, indent=2))
    elif records != json.loads((HERE/"RECEIPT.json").read_text()):
        raise SystemExit("FAIL: measured complete-sign release differs from the receipt")
    else:
        print("OW-17 PASS. Eventual exit 1, mean", records["cell"]["both_signs"]["mean_cycles_from_compact"], "cycles.")
