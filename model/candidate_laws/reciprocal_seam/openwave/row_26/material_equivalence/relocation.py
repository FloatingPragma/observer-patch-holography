"""Compare two equally weighed source ensembles at the same exterior stock reader."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import permutations
import json
from math import ceil, factorial, floor, isqrt

import numpy as np
from scipy.linalg import expm
from scipy.sparse import coo_matrix

from tools.strict_json import load as load_json
from ....electric import swap_term
from ...receipts import matches
from ..rim_capacity.acquire import BIRTHS, GUARD, KAPPA, PRIVATE, load
from .material import HERE, POINTER_BASE, SURVEY, action, powers, prepare, require, stock_at


RECEIPT = HERE / "relocation.json"
ARMS = {"ordinary": (4, 4), "shared": (0, 4), "private": (4, 0)}
EXPOSURES = (Q(1, 2), Q(1), Q(2))
FULL_READ = Q(1, 128)


def mouth_coefficients(bank, inner, norm):
    """Coefficients of the vacancy probability for vectors (2H-c)^k v."""
    return [
        sum(Q((-1)**(n//2+i) * inner(bank[i], bank[n-i]),
              norm * 2**n * factorial(i) * factorial(n-i)) for i in range(n+1))
        for n in (0, 2, 4, 6)
    ]


def local_inner(a, b):
    if len(a) > len(b):
        a, b = b, a
    return sum(value * b.get(key, 0) for key, value in a.items() if key[0] & 1)


def probability_band(bank, detected, exposure, norm):
    """Project the Taylor wave and bound its error using the next vector norm."""
    degree = len(bank) - 2
    p, q = exposure.numerator, 2*exposure.denominator
    denominator = factorial(degree)*q**degree
    wave = defaultdict(lambda: [0,0])
    for k in range(degree+1):
        scale = (factorial(degree)//factorial(k)) * q**(degree-k) * p**k
        if k % 4 in (1,2):
            scale = -scale
        for key, value in bank[k].items():
            if detected(key):
                wave[key][k % 2] += value*scale
    probability = Q(sum(x*x+y*y for x,y in wave.values()), norm*denominator**2)
    squared = Q(sum(v*v for v in bank[-1].values()), norm)
    upper_norm = isqrt(squared.numerator // squared.denominator)
    if upper_norm**2 < squared:
        upper_norm += 1
    tail = upper_norm * (exposure/2)**(degree+1) / factorial(degree+1)
    error = tail * (2+tail)
    return probability-error, probability+error


def independent_jet(wave, links, kappa):
    """Use native signed stock/flux swaps on all closed walks of length <= 6."""
    sites = max(max(a, b).bit_length() for a, b, _ in links)
    pairs = [(a.bit_length()-1, b.bit_length()-1) for a, b, _ in links]
    original = {
        (tuple(stock_at(key, 1 << s) for s in range(sites)),
         tuple(3 * ((key[2] // stride) % POINTER_BASE - POINTER_BASE // 2)
               for _, _, stride in links)): value for key, value in wave.items()
    }

    def transitions(state):
        stocks, flux = state
        diagonal = 0
        for k, (a, b) in enumerate(pairs):
            left, right = stocks[a], stocks[b]
            if left == right:
                continue
            term = swap_term(left, right, flux[k])
            output, pointer = list(stocks), list(flux)
            output[a], output[b], pointer[k] = term.left, term.right, term.flux
            diagonal += 1 + 2*kappa*(load(left)-load(right))**2
            yield (tuple(output), tuple(pointer)), -1
        yield state, diagonal

    # Between two prepared amplitudes a walk leaving this ball needs at
    # least four outward and four return swaps. Preserve all diagonals.
    seen = set(original)
    frontier = seen.copy()
    for _ in range(3):
        frontier = {out for state in frontier for out, _ in transitions(state)} - seen
        seen.update(frontier)
    states = sorted(seen)
    index = {state: i for i, state in enumerate(states)}
    row, col, data = [], [], []
    for i, state in enumerate(states):
        for out, gain in transitions(state):
            if out in index:
                row.append(index[out])
                col.append(i)
                data.append(gain)
    operator = coo_matrix((data, (row, col)), shape=(len(seen), len(seen))).tocsr()
    norm = sum(v*v for v in original.values())
    # Bound every power and scalar product in the integer sparse calculation.
    require(norm * int(abs(operator).sum(axis=1).max())**6 < 2**63,
            "The closed-walk certificate needs wider integer arithmetic")
    bank = [np.array([original.get(s, 0) for s in states], dtype=np.int64)]
    for _ in range(6):
        bank.append(operator @ bank[-1])
    mask = [s[0][0] == 0 for s in states]
    return mouth_coefficients(bank, lambda a,b: int(a[mask] @ b[mask]), norm)


def path_spectrometer(stocks, kappa, exposure):
    """Vacancy probability after free release of three commissioned bonds."""
    states = sorted(set(permutations(stocks)))
    index = {s: i for i, s in enumerate(states)}
    h2 = np.zeros((len(states), len(states)), dtype=int)
    for i, s in enumerate(states):
        for a in range(3):
            b = a + 1
            out = list(s)
            out[a], out[b] = s[b], s[a]
            h2[i, i] += 2*kappa*(load(s[a])-load(s[b]))**2 + 1
            h2[index[tuple(out)], i] -= 1
    v = expm(-0.5j*float(exposure)*h2)[:, index[stocks]]
    require(abs(np.vdot(v,v)-1) < 1e-12, "Detector probabilities do not sum to one")
    numeric = sum(abs(z)**2 for s, z in zip(states, v, strict=True) if s[-1] == 0)
    op = h2.astype(object) - 3*(kappa+1)*np.eye(len(states),dtype=object)
    # Each bond contributes a nonnegative operator bounded by kappa+1 here.
    column = np.eye(len(states), dtype=object)[index[stocks]]
    bank = []
    for _ in range(130):
        bank.append(dict(zip(states, column, strict=True)))
        column = op @ column
    lo, hi = probability_band(bank, lambda s: s[-1] == 0, exposure, 1)
    require(lo - Q(1,10**12) <= numeric <= hi + Q(1,10**12),
            "Direct spectral evolution misses the certified path reading")
    return lo, hi


def path_weights(wave, links, masks):
    """Trace out the outside stocks, unexposed pointers and all collar records."""
    active = {a | b for a,b in zip(masks, masks[1:])}
    strides = [stride for a,b,stride in links if a | b in active]
    require(len(strides) == 3, "The three-link private-source path is missing")
    by_environment = defaultdict(list)
    for key, amp in wave.items():
        vacancy, charged, pointer = key
        stocks = tuple(stock_at(key, site) for site in masks)
        digits = tuple((pointer // stride) % POINTER_BASE for stride in strides)
        parked = pointer - sum(d*stride for d,stride in zip(digits,strides,strict=True))
        by_environment[vacancy & ~sum(masks), charged & ~sum(masks), parked].append((stocks, digits, amp))
    result = defaultdict(Q)
    norm = sum(v*v for v in wave.values())
    for terms in by_environment.values():
        require(len(terms) == 1, "The reduced preparation contains a retained coherence")
        stocks, digits, amplitude = terms[0]
        require(all(d == POINTER_BASE//2 for d in digits), "Incoming path flux differs")
        result[stocks] += Q(amplitude**2,norm)
    require(len(result) == 4 and set(result.values()) == {Q(1,4)}, "Different path input weights")
    return result


def experiment():
    survey = load_json(SURVEY)
    bonds = survey["source_bonds"]
    ring = survey["exterior_ring"]
    sites = ring + sorted({a for e in bonds for a in e} - set(ring))
    path = (PRIVATE, BIRTHS[0][0], GUARD, ring[0])
    masks = tuple(1 << sites.index(a) for a in path)
    panels = {}
    for kappa in (int(KAPPA), 0):
        arms = {}
        for name, (shared, private) in ARMS.items():
            jets = {}
            bands = {}
            for tag in (0,4):
                wave, links = prepare(survey, tag, shared, private=private)
                norm = sum(v*v for v in wave.values())
                mounted = action(wave, links[:len(bonds)], kappa, 0)
                energy = Q(sum(v*mounted.get(key,0) for key,v in wave.items()), 2*norm)
                _, bank = powers(wave, links, kappa, 10 if kappa == KAPPA else 6)
                jet = mouth_coefficients(bank, local_inner, norm)
                require(jet == independent_jet(wave, links, kappa), "Independent mouth jets differ")
                if kappa == KAPPA:
                    bands[str(tag)] = probability_band(bank, lambda z: z[0] & 1, FULL_READ, norm)
                weights = path_weights(wave, links, masks)
                if jets:
                    require(energy == previous_energy and weights == previous_weights,
                            "Complementary packets give different local calibration")
                previous_energy, previous_weights = energy, weights
                jets[str(tag)] = jet
            probabilities = []
            for t in EXPOSURES:
                lo = hi = Q(0)
                for s,p in weights.items():
                    a,b = path_spectrometer(s,kappa,t)
                    lo += p*a
                    hi += p*b
                probabilities.append((lo,hi))
            arms[name] = dict(energy=energy, jets=jets, path=probabilities, full=bands)
        ordinary, shared, private = (arms[k] for k in ARMS)
        if kappa == KAPPA:
            require([str(ordinary["energy"]), str(shared["energy"])] == survey["mounted_source_energies"],
                    "Mounted source energies differ from the original calibration")
        weight = (shared["energy"]-ordinary["energy"]) / (private["energy"]-ordinary["energy"])
        require(0 < weight < 1, "Private switch cannot match this source energy")
        differences = {}
        for name, arm, w in (("shared",shared,1), ("matched_private",private,weight)):
            differences[name] = {
                "full_jet_in_vacancy_and_single_preparations": {
                    tag: [str(w*(a-b)) for a,b in zip(vals, ordinary["jets"][tag],strict=True)]
                    for tag,vals in arm["jets"].items()
                },
                "three_bond_vacancy_contrast": [
                    rounded(w*(a-d), w*(b-c))
                    for (a,b),(c,d) in zip(arm["path"],ordinary["path"],strict=True)
                ],
            }
            if kappa == KAPPA:
                differences[name]["full_contrast_in_1e_minus_18"] = {
                    tag: [floor(10**18*w*(a-ordinary["full"][tag][1])),
                          ceil(10**18*w*(b-ordinary["full"][tag][0]))]
                    for tag,(a,b) in arm["full"].items()
                }
        panels[str(kappa)] = {
            "mounted_energies": [str(arms[name]["energy"]) for name in ARMS],
            "private_switch_weight": str(weight),
            "full_vacancy_jets": {k:{t:list(map(str,v)) for t,v in a["jets"].items()} for k,a in arms.items()},
            "three_bond_vacancy_probabilities": {k:[rounded(*p) for p in a["path"]] for k,a in arms.items()},
            "contrasts_to_ordinary": differences,
        }
    return {"release": "20261203-electric-seams-v1", "manifests":survey["manifests"],
            "native_primary_kernel_sha256": survey["native_primary_kernel_sha256"],
            "source_booking_sha256_lf": sha256(SURVEY.read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
            "reader":ring[0], "three_bond_path":path,
            "arms":list(ARMS), "jet_orders":[0,2,4,6], "full_exposure":str(FULL_READ),
            "path_exposures":list(map(str,EXPOSURES)),
            "panels_by_load_gain":panels}


def rounded(lower, upper):
    low, high = (round(10**12 * v) for v in (lower, upper))
    require(low == high, "Path probability does not resolve its reported digit")
    return f"{low/10**12:.12f}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = experiment()
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8", newline="\n")
    elif not matches(RECEIPT, result):
        raise ValueError("The energy relocation receipt differs")
    print("Verified the equally weighed source switches, full release jets and three-bond returns.")


if __name__ == "__main__":
    main()
