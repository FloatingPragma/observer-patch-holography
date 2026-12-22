"""Read both material arms across all positive and negative public sign records."""
import argparse
import json
import math
import random
from fractions import Fraction as F
from pathlib import Path

if __package__:
    from ...row_17.complete_release.ring import ring
else:
    from ring import ring

HERE = Path(__file__).resolve().parent


def material_wave(words, d):
    # Unnormalized integer wave. A word includes both colour assignments with equal amplitude.
    vector = [0]*len(words)
    lookup = {w:j for j,w in enumerate(words)}
    for j in range(6):
        if d == 0:
            vector[lookup[(2*j,2*j+1)]] = (-1)**j
        else:
            k = (j+d)%6
            for a in (2*j,2*j+1):
                for b in (2*k,2*k+1):
                    vector[lookup[tuple(sorted((a,b)))]] += (-1)**j
    return vector


def clock(left, right, permutations, swap_only):
    original = [[a*b for b in right] for a in left]
    weight = sum(sum(x*x for x in row) for row in original)
    matrix = original
    scale = 1
    ticks = []
    for n in range(7):
        numerator = sum(a*b for row,initial in zip(matrix,original) for a,b in zip(row,initial))
        ticks.append(F(numerator,scale*weight))
        if n == 6:
            break
        for p in permutations:
            flipped = [[matrix[i][j] for j in p] for i in p]
            if swap_only:
                matrix = flipped
            else:
                matrix = [[a+b for a,b in zip(row,other)] for row,other in zip(matrix,flipped)]
                scale *= 2
    return ticks


def positive_return(vector, permutations):
    result = vector[:]
    for p in permutations:
        result = [x+result[j] for x,j in zip(result,p)]
    return F(sum(x*y for x,y in zip(vector,result)),2**len(permutations)*sum(x*x for x in vector))


def passive_clock(words, compact, separated, contacts):
    # The physical ports receive fresh independent AA and BB standards matching
    # either launch's one-port marginal, even after the live material evolves.
    minus = []
    for wave in (compact,separated):
        norm = sum(x*x for x in wave)
        for port in range(12):
            marked = F(sum(x*x for w,x in zip(words,wave) if port in w), norm)
            marginal = [1-marked, marked/2, marked/2]
            minus.append((1-sum(v*v for v in marginal))/2)
    assert len(set(minus)) == 1
    p = minus[0]**2
    alpha = p/contacts
    def radius(coefficient):
        return (math.sqrt(1-3*coefficient**2/4)-coefficient/2)/(1+coefficient)
    size = 65536
    banks = {}
    for seed in (310171,310229):
        rng = random.Random(seed)
        banks[str(seed)] = [sum(rng.random()<float(minus[0]) for _ in range(size)) for _ in range(2)]
    margin = math.sqrt(math.log(800)/(2*size))
    low = min(n/size for counts in banks.values() for n in counts)-margin
    return {"like_minus":str(minus[0]), "independent_double_minus":str(p),
            "disk_coefficient":str(alpha),"radius_at_two_pi_over_three":round(radius(float(alpha)),12),
            "shots_per_like_bank":size,"AA_BB_negative_draws":banks,
            "simultaneous_99pct_half_width":round(margin,12),
            "conservative_99pct_radius_upper":round(radius(max(0,low)**2/contacts),12)}


def calculate(path, changed):
    words, perms = ring(path)
    a, c = (material_wave(words,d) for d in (0,2))
    result = {}
    for key, right in (("compact_reference",a),("separated_reference",c)):
        ticks = clock(a,right,perms,changed)
        control = clock(a,right,perms,True)
        positive = (ticks[1]/2**len(perms) if changed else
                    positive_return(a,perms)*positive_return(right,perms))
        differences = ticks
        minima = []
        while differences:
            minima.append(str(min(differences)))
            differences = [x-y for x,y in zip(differences,differences[1:])]
        result[key] = {"real_contrast":list(map(str,ticks)),"imaginary_contrast":["0"]*len(ticks),
                       "all_plus_contrast_at_one":str(positive),
                       "histories_with_a_minus_at_one":str(ticks[1]-positive),
                       "minimum_of_each_alternating_difference":minima,
                       "changed_swap_real":list(map(str,control))}
    # Complete common-success X/Y banks: path sign, opposite sign, material complement.
    a_ret = clock(a,a,perms,changed)
    c_ret = clock(c,c,perms,changed)
    result["separated_reference"]["banks"] = []
    for pa,pc,contrast in zip(a_ret,c_ret,result["separated_reference"]["real_contrast"]):
        accepted = (pa+pc)/2
        x = F(contrast)
        result["separated_reference"]["banks"].append({
            "X":[str((accepted+x)/2),str((accepted-x)/2),str(1-accepted)],
            "Y":[str(accepted/2),str(accepted/2),str(1-accepted)]})
    examples = {}
    for seed in (312421,312443):
        rng = random.Random(seed)
        lab = {}
        for stop in (1,3):
            lab[str(stop)] = {}
            for basis, bank in result["separated_reference"]["banks"][stop].items():
                plus, minus, _ = map(F,bank)
                counts = [0,0,0]
                cut1,cut2 = float(plus),float(plus+minus)
                for _ in range(65536):
                    u = rng.random()
                    counts[0 if u<cut1 else 1 if u<cut2 else 2] += 1
                lab[str(stop)][basis] = counts
        examples[str(seed)] = lab
    result["simulated_material_returns"] = {"plus_minus_complement":examples,"shots_per_bank":65536,
        "simultaneous_99pct_half_width":round(math.sqrt(math.log(2*24/.01)/(2*65536)),12)}
    result["passive_fixed_stock"] = passive_clock(words,a,c,len(perms))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit",action="store_true")
    parser.add_argument("--mutate",action="store_true",help="replace each comparison by a certain interchange")
    options=parser.parse_args()
    records=calculate(json.loads((HERE/"INPUT.json").read_text())["cell"],options.mutate)
    if options.emit:
        print(json.dumps(records,indent=2))
    elif records != json.loads((HERE/"RECEIPT.json").read_text()):
        raise SystemExit("FAIL: the two-material return differs from the receipt")
    else:
        print("OW-31 PASS. Complete-sign material contrast at one cycle =",records["separated_reference"]["real_contrast"][1])
