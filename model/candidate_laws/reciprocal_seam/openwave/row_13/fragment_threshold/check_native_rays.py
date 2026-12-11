"""Weigh the frozen trials again as literal colour words and site swaps."""

import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import floor, gcd, isqrt, lcm

import numpy as np
import sympy as sp

from .free_fragments import colour_matrices, HERE
from .spectral import require

WORDS = sorted(set(permutations((1, 1, 2, 2, 3, 3))))
PAIRS = ((0, 2), (1, 4), (3, 5))


def epsilon(t):
    return 0 if len(set(t)) < 3 else (-1) ** sum(a > b for a, b in combinations(t, 2))


def representation():
    # Embed the tableaux into the physical six-colour words using only
    # products of two alternating triples and the five actual neighbour swaps.
    triple_sides = [s for s in combinations(range(6), 3) if 0 in s]
    frame = sp.Matrix(
        [
            [
                epsilon([w[i] for i in left]) * epsilon([w[i] for i in range(6) if i not in left])
                for left in triple_sides
            ]
            for w in WORDS
        ]
    )
    independent = frame[:, list(frame.rref()[1])]
    ix = list(independent.T.rref()[1])
    inv = independent[ix, :].inv()
    S, _, _, D = colour_matrices((2, 2, 2))
    x = sp.Matrix(5, 5, sp.symbols("z:25"))
    equations = []
    for k, s in enumerate(S):
        moved = [WORDS.index((*w[:k], w[k + 1], w[k], *w[k + 2 :])) for w in WORDS]
        native = inv * independent[[moved[i] for i in ix], :]
        require(independent * native == independent[moved, :], "Native colour map left the singlet")
        equations.extend(D * native * x - x * sp.Matrix(s))
    kernel = sp.linear_eq_to_matrix(equations, list(x))[0].nullspace()
    require(len(kernel) == 1, "Intertwiner should be unique up to scale")
    embedding = independent * kernel[0].reshape(5, 5)
    factor = lcm(*(int(v.q) for v in embedding))
    integers = np.array(embedding * factor, dtype=np.int64)
    return integers // gcd(*(abs(int(v)) for v in integers.flat))


def square(vector):
    # Split integer limbs before dot products; their accumulated terms fit
    # int64 and Python integers recombine them without a word-size limit.
    raw = vector.ravel()
    require(raw.size * (2**16) ** 2 < 2**63, "Limb dot product too large")
    base = 2**16
    digits = []
    while np.max(abs(raw), initial=0) >= base:
        digits.append(raw % base)
        raw = raw // base
    digits.append(raw)
    return sum(
        (1 if i == j else 2) * base ** (i + j) * int(x @ y)
        for i, x in enumerate(digits)
        for j, y in enumerate(digits[: i + 1])
    )


def upper_root(value, precision=10**15):
    require(value >= 0, "Negative squared error")
    numerator = value.numerator * precision**2
    lower = isqrt(numerator // value.denominator)
    return Fraction(lower + int(lower**2 * value.denominator < numerator), precision)


def filter_reading(variance, mean, threshold, joint, charge):
    gap = threshold - mean
    require(gap > 0, "Filter intersects the mean")
    high = variance / gap**2
    delta = upper_root(high)
    sigma = upper_root(variance)
    readings = {}
    for time in (0, 1000):
        error = delta + time * sigma
        lower = (joint - error) / (charge + error)
        require(
            joint > error and charge > error and 3 * lower > 1,
            "Filtered witness failed the colour test",
        )
        readings[str(time)] = {
            "uniform_event_error_at_most": str(error),
            "three_odd_given_charge_lower_millionths": floor(10**6 * lower),
        }
        # Verify the rounded bound by an integer inequality.
        require(
            Fraction(readings[str(time)]["three_odd_given_charge_lower_millionths"], 10**6) <= lower,
            "Conditional rate rounded inward",
        )
    return {
        "filter_below_energy": str(threshold),
        "exact_variance": str(variance),
        "above_filter_probability_at_most": str(high),
        "sigma_upper": str(sigma),
        "own_meter_exposure": readings,
        "protocol_sha256": sha256((HERE / "ENERGY_FILTER.md").read_bytes()).hexdigest(),
    }


def test(name, lowers, B, saved):
    received = gzip.decompress((HERE / f"{name}-ray.i64.gz").read_bytes())
    record = saved["sources"][name]["whole"]["12"]
    require(sha256(received).hexdigest() == record["trial_i64_sha256"], "Wrong trial")
    coeff = np.frombuffer(received, dtype="<i8").reshape(-1, 5)
    require(5 * int(np.max(abs(coeff))) * int(np.max(abs(B))) < 2**60, "Unsafe raw expansion")
    amps = coeff @ B.T
    placements = []
    accepted = []
    for c in combinations(range(12), 6):
        for l in combinations(sorted(set(range(12)) - set(c)), lowers):
            word = tuple(1 if j in c else 5 if j in l else 0 for j in range(12))
            placements.append(word)
            observers = [{c[i], c[j]} for i, j in PAIRS]
            ambiguous = False
            for j in l:
                nearest = min(abs(j - s) for s in c)
                labels = {
                    i
                    for i, selected in enumerate(PAIRS)
                    if any(abs(j - c[s]) == nearest for s in selected)
                }
                if len(labels) != 1:
                    ambiguous = True
                    break
                observers[labels.pop()].add(j)
            signed = [sum(1 if s in c else -3 for s in group) for group in observers]
            # Read just the outward faces of each disjoint set in the fixed field
            # reference. Interior links cancel; the cut reader sees no colour labels.
            electric = [0]
            for v in word:
                electric.append(electric[-1] + {0: 0, 1: 1, 5: -3}[v])
            for group, target in zip(observers, signed):
                cut = sum(electric[j + 1] for j in group if j + 1 not in group) - sum(
                    electric[j] for j in group if j - 1 not in group
                )
                require(cut == target, "Facing electric cut differs from material tag")
            require(electric[-1] - electric[0] == 6 - 3 * lowers, "Whole-source field changed")
            accepted.append(
                not ambiguous and sorted(signed) == ([-1, -1, 2] if lowers == 2 else [-1, 2, 2])
            )
    require(len(placements) == len(amps), "Unknown placement ordering")
    loc = {w: i for i, w in enumerate(placements)}
    material = field = 0
    h18 = np.zeros_like(amps)
    # The largest reachable |prefix| is six in either inventory.
    require(11 * (18 + 36) * int(np.max(abs(amps))) < 2**62, "Native Hamiltonian may overflow")
    for k in range(11):
        peers = []
        perms = []
        maps = [
            np.arange(90),
            *[
                np.array([WORDS.index((*w[:j], w[j + 1], w[j], *w[j + 2 :])) for w in WORDS])
                for j in range(5)
            ],
        ]
        flux = []
        for w in placements:
            a, b = w[k : k + 2]
            peers.append(loc[(*w[:k], b, a, *w[k + 2 :])])
            perms.append(1 + w[:k].count(1) if a == b == 1 else 0)
            flux.append(sum({0: 0, 1: 1, 5: -3}[a] for a in w[: k + 1]))
        moved = amps[np.array(peers)[:, None], np.array(maps)[perms]]
        material += square(amps - moved)
        flux_array = np.array(flux)[:, None]
        require(int(np.max(abs(flux_array))) <= 6, "Flux bound exceeded")
        field += square(amps * flux_array)
        h18 += 9 * (amps - moved) + (flux_array**2) * amps
    norm = square(amps)
    energy = Fraction(material, 4 * norm) + Fraction(field, 18 * norm)
    # Polarization checks the first moment against the independent work sums.
    require(
        Fraction(square(amps + h18) - square(amps - h18), 4 * 18 * norm) == energy,
        "First moment differs",
    )
    variance = Fraction(square(h18), 18**2 * norm) - energy**2
    bound = record["certified_energy_1e4"]
    require(bound[0] <= 10000 * energy <= bound[1], "Native energy outside bounds")
    paired = np.array(
        [
            sum(
                epsilon(rgb)
                * np.prod([epsilon((rgb[p], w[a], w[b])) for p, (a, b) in enumerate(PAIRS)])
                for rgb in permutations((1, 2, 3))
            )
            for w in WORDS
        ],
        dtype=np.int64,
    )
    require(int(paired @ paired) == 48, "Wrong physical pair vector")
    passed = amps @ paired
    joint = Fraction(square(passed[accepted]), 48 * norm)
    conditional = Fraction(square(passed[accepted]), 48 * square(amps[accepted]))
    results = record["joint_charge_colour"]
    for prob, limits in [
        (joint, results["incident_probability_millionths"][0]),
        (conditional, results["given_charge_three_odd_millionths"]),
    ]:
        require(limits[0] <= 10**6 * prob <= limits[1], "Native joint reading differs")
    print(
        name, "native energy", float(energy), "joint", float(joint), "given charge", float(conditional)
    )

    return {
        "trial_sha256": sha256(received).hexdigest(),
        "material_placements": len(placements),
        "cuts_checked": 3 * len(placements),
        "outer_flux_thirds": 6 - 3 * lowers,
        "expected_energy": str(energy),
        "electric_energy": str(Fraction(field, 18 * norm)),
        "joint_probability": str(joint),
        "conditional_colour_probability": str(conditional),
        "subthreshold_persistence": filter_reading(
            variance,
            energy,
            Fraction(min(v[0] for v in saved["sources"][name]["fragments"]["12"].values()), 10000),
            joint,
            joint / conditional,
        ),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    B = representation()
    saved = json.loads((HERE / "wide-paths.json").read_bytes())
    results = {
        "manifest_sha256": saved["manifest_sha256"],
        "sources": {
            name: test(name, lowers, B, saved) for name, lowers in [("neutral", 2), ("charged", 1)]
        },
    }
    path = HERE / "native-rays.json"
    if args.write:
        path.write_text(json.dumps(results, indent=2) + "\n")
    else:
        require(results == json.loads(path.read_bytes()), "Raw word and cut replay differs")
