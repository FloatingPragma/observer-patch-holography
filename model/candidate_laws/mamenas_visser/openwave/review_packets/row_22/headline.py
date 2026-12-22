"""Count all carrier distances and minimize the recorded negative-sign debit."""
import argparse
import json
import math
import random
from collections import Counter, deque
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent


def pair_sign(permutation):
    n = len(permutation)
    # <vec U|S|vec U> counts the occupied coefficients fixed by transposition.
    unchanged = sum(permutation[permutation[j]] == j for j in range(n))
    return (1-F(unchanged,n))/2


def graph_distances(cells, internal, external):
    n = 12*cells
    neighbours = [[] for _ in range(n)]
    for k in range(cells):
        for p, q in internal:
            a, b = 12*k+p, 12*k+q
            neighbours[a].append(b)
            neighbours[b].append(a)
    for a,b in external:
        neighbours[a].append(b)
        neighbours[b].append(a)
    histogram = Counter()
    examples = {}
    for a in range(n):
        depths = [-1]*n
        depths[a] = 0
        todo = deque([a])
        while todo:
            u = todo.popleft()
            for v in neighbours[u]:
                if depths[v] == -1:
                    depths[v] = depths[u]+1
                    todo.append(v)
        if -1 in depths:
            raise ValueError("disconnected carrier")
        histogram.update(depths[a+1:])
        for d in range(1,max(depths)+1):
            if d not in examples:
                b = depths.index(d)
                examples[d] = [a,b,len(neighbours[a]),len(neighbours[b])]
        if a == 0:
            zero_ecc = max(depths)
    assert sum(histogram.values()) == n*(n-1)//2
    assert histogram[1] == sum(map(len,neighbours))//2
    return histogram, examples, zero_ecc


def record(d, example, source_sign, flux):
    _, _, da, db = example
    adjacent = int(d == 1)
    boundary_floor = F(1,3)
    singles = (da+db)*boundary_floor
    pair = (da+db-2*adjacent)*boundary_floor + adjacent*source_sign
    # Divert a fraction flux of an occupied link's positive outcomes into minus.
    # A least-cost unit-parity path has two endpoint edges and d-2 host edges,
    # or one edge joining both pins at direct contact.
    weight = 1-source_sign if adjacent else d-2 + 2*(1-boundary_floor)
    minimum = pair + flux*weight
    return {"pair":str(minimum),"single_a":str(da*boundary_floor),
            "single_b":str(db*boundary_floor),"excess_over_native_single_pins":str(minimum-singles)}


def calculate(data, changed):
    output = {}
    pair_types = {"trace": pair_sign((0,1,2)), "cyclic": pair_sign((1,2,0))}
    for raw, external in data["external"].items():
        hist, examples, zero = graph_distances(int(raw),data["internal"],external)
        rows = []
        for d in sorted(hist):
            x = examples[d]
            rows.append({"hops":d,"pairs":hist[d],"example_and_degrees":x,
                         "native":{key:record(d,x,sg,F(1,2) if changed else F(0)) for key,sg in pair_types.items()},
                         "changed_flux":{key:record(d,x,sg,F(1,2)) for key,sg in pair_types.items()}})
        output[raw] = {"diameter":max(hist),"from_zero":zero,"shells":rows}
    native_edge = {"host":F(0),"pin_to_host":F(1,3),**pair_types}
    distributions = {**native_edge,**{"flux_"+k:v+(1-v)/2 for k,v in native_edge.items()}}
    draws = {}
    for seed in (220617,220657):
        rng = random.Random(seed)
        lab = {}
        for label, probability in distributions.items():
            negative = sum(rng.random()<float(probability) for _ in range(65536))
            lab[label] = {"negative":negative,"positive":65536-negative}
        draws[str(seed)] = lab
    output["simulated_edge_assays"] = {"draws":draws,"shots_per_edge_type":65536,
        "negative_probabilities":{k:str(v) for k,v in distributions.items()},
        "simultaneous_99pct_half_width":round(math.sqrt(math.log(2*16/.01)/(2*65536)),12)}
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit",action="store_true")
    parser.add_argument("--mutate",action="store_true",help="activate a tension-carrying flux field")
    args = parser.parse_args()
    result = calculate(json.loads((HERE/"INPUT.json").read_text()),args.mutate)
    if args.emit:
        print(json.dumps(result,indent=2))
    elif result != json.loads((HERE/"RECEIPT.json").read_text()):
        raise SystemExit("FAIL: the colour-separation census differs from the receipt")
    else:
        print("OW-22 PASS. Free-interior native tail 0 through",result["320"]["diameter"],"hops.")
