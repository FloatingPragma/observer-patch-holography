"""Fit and independently certify an exterior energy reader from finite observer counts."""

import argparse
from fractions import Fraction as Q
import json
from math import isqrt
from pathlib import Path

import numpy as np
import sympy as sp

from . import passive


HERE = Path(__file__).parent
TRAIN = 2**32
VALIDATE = 2**36
HELD = 2**32
SEEDS = (26320261, 26320262, 26320263, 26320264, 26320265)
ENERGY_LIMIT = Q(1, 4)
HOEFFDING_EXPONENT = 12


def standards():
    """Four sharp words and the real and imaginary interference on each pair."""
    basis = np.eye(4, dtype=complex)
    states = {}
    for j in range(4):
        states[f"word_{j}"] = np.outer(basis[j], basis[j])
    for j in range(4):
        for k in range(j+1, 4):
            for name, phase in (("plus", 1), ("quadrature", 1j)):
                v = basis[j]+phase*basis[k]
                states[f"{name}_{j}_{k}"] = np.outer(v, v.conj())/2
    return states


def local_meter(birth):
    basis = np.eye(4)
    diagonal = [np.outer(basis[j], basis[j]) for j in (birth, 0)]
    parities = []
    for j in range(1, 4):
        odd = basis[0]-basis[j]
        parities.append(np.outer(odd, odd)/2)
    return [*diagonal, *parities]


def reference(counts, n):
    birth, home, *odds = counts
    return Q(171, 2) + Q(sum(odds)-33*birth-home, n)


def observe(state, effects, n, generator):
    counts = []
    for matrix in effects:
        p = np.trace(state@matrix)
        if abs(p.imag) > 1e-12 or not -1e-12 <= p.real <= 1+1e-12:
            raise ArithmeticError("Invalid binary receiver effect")
        # Publish one sampling convention independent of platform-level float noise.
        probability = min(1., max(0., round(float(p.real), 12)))
        counts.append(int(generator.binomial(n, probability)))
    return counts


def cohort(states, exterior, local, n, generator):
    return {name: {"arrivals": observe(state, exterior, n, generator),
                   "local": observe(state, local, n, generator)}
            for name, state in states.items()}


def binary_counts(row, key, n, count):
    values = row[key]
    if (type(n) is not int or n <= 0 or len(values) != count or
            any(type(v) is not int or not 0 <= v <= n for v in values)):
        raise ValueError(f"{key} requires {count} complete binary banks")
    return values


def fit(records, n):
    """Only exterior and local training counts enter the estimated coefficients."""
    names = standards().keys()
    if set(records) != names:
        raise ValueError("Missing or unexpected calibration preparation")
    x = sp.Matrix([[1, *(sp.Rational(v, n) for v in binary_counts(records[k], "arrivals", n, 9))]
                   for k in names])
    y = sp.Matrix([reference(binary_counts(records[k], "local", n, 5), n) for k in names])
    normal = x.T*x
    if normal.det() == 0:
        raise ValueError("The exterior receiver cannot resolve the training standards")
    weights = normal.inv()*(x.T*y)
    return [Q(round(Q(w)*10**6), 10**6) for w in weights]


def decode(arrivals, weights, n):
    v = binary_counts({"arrivals": arrivals}, "arrivals", n, len(weights)-1)
    return weights[0] + sum(w*Q(k, n) for w, k in zip(weights[1:], v, strict=True))


def probability_error(n, simulation_error):
    if type(n) is not int or n <= 0 or not 0 <= simulation_error <= 1:
        raise ValueError("A probability bound needs positive copies and a valid simulation allowance")
    # Hoeffding with x=12 and an upward-rounded square root. The rational
    # allowance also covers projection to the nearest 12-decimal binomial input.
    scale = 10**15
    radius = isqrt(HOEFFDING_EXPONENT*scale**2//(2*n))+1
    return Q(radius, scale) + simulation_error + Q(1, 10**12)


def certify(records, weights, n, simulation_error):
    if set(records) != standards().keys():
        raise ValueError("Every diagonal, real pair and imaginary pair needs a validation bank")
    residuals = []
    for row in records.values():
        known = reference(binary_counts(row, "local", n, 5), n)
        inferred = decode(row["arrivals"], weights, n)
        residuals.append(abs(known-inferred))
    # One empirical residual for each standard bounds its true residual by u.
    # Diagonals then have magnitude <=u, off-diagonal real/imaginary parts <=2u.
    # Every eigenvalue of the Hermitian residual has magnitude <=(1+6 sqrt(2))u.
    l1 = sum(map(abs, weights[1:]))
    u = max(residuals)+(37+l1)*probability_error(n, simulation_error)
    return max(residuals), Q(19, 2)*u


def enclosure(lo, hi, scale=10**8):
    return [int(lo*scale//1)/scale, -int(-hi*scale//1)/scale]


def run(calibration=None):
    c = passive.calibration() if calibration is None else calibration
    effects = np.asarray(c["effects"], dtype=complex)
    material = np.asarray(c["material"], dtype=float)
    basis = list(c["basis"])
    local = local_meter(basis.index(1597149965))
    if not np.array_equal(85.5*np.eye(4)-33*local[0]-local[1]+sum(local[2:]), material):
        raise ArithmeticError("The local reference must weigh the complete original material source")
    states = standards()
    train_rng, validation_rng, held_rng, opposite_rng, local_rng = [np.random.default_rng(s) for s in SEEDS]
    train = cohort(states, effects, local, TRAIN, train_rng)
    weights = fit(train, TRAIN)
    validation = cohort(states, effects, local, VALIDATE, validation_rng)
    simulation_error = Q(c["effect_error"])
    residual, bound = certify(validation, weights, VALIDATE, simulation_error)
    l1 = sum(map(abs, weights[1:]))
    halfwidth = bound+l1*probability_error(HELD, simulation_error)
    if halfwidth >= ENERGY_LIMIT:
        raise ArithmeticError("Calibration did not certify the declared held energy resolution")
    reordered = {key: dict(row, arrivals=row["arrivals"][1:] + row["arrivals"][:1])
                 for key, row in validation.items()}
    wrong_residual, _ = certify(reordered, weights, VALIDATE, simulation_error)
    if wrong_residual - (37+l1)*probability_error(VALIDATE, simulation_error) <= ENERGY_LIMIT:
        raise ArithmeticError("Validation failed to distinguish the mislabelled charge appointments")
    aligned = sp.Matrix([3, 4, 0, 0])/5
    reversed_phase = sp.Matrix([3, -4, 0, 0])/5
    a = sp.Matrix([1, 1, 1, sp.I])/2
    b = sp.Matrix([1, 1, sp.I, sp.I])/2
    held_states = {"side_aligned": aligned*aligned.H, "side_reversed": reversed_phase*reversed_phase.H,
                   "complex_mixture": (2*a*a.H+b*b.H)/3}
    exact_material = sp.Matrix(material).applyfunc(sp.Rational)
    held = {}
    for name, state in held_states.items():
        if any(np.array_equal(np.array(state, dtype=complex), known) for known in states.values()):
            raise ValueError("A held preparation duplicates a calibration standard")
        truth = Q(sp.trace(state*exact_material))
        local_counts = observe(np.array(state, dtype=complex), local, HELD, local_rng)
        local_read = reference(local_counts, HELD)
        # Five local binary queries have coefficients -33, -1, 1, 1, 1.
        local_halfwidth = 37*probability_error(HELD, 0)
        if abs(local_read-truth) > local_halfwidth:
            raise ArithmeticError(f"The held local meter misses the original energy for {name}")
        panel = {"independent_material": str(truth),
                 "local_reference": {"counts": local_counts,
                                     "energy": enclosure(local_read-local_halfwidth, local_read+local_halfwidth)}}
        for owner, port, generator in ((c["receiver"], effects, held_rng),
                                       (c["paired_receiver"], c["paired_effects"], opposite_rng)):
            # Each port accepts its own six terminal words. The opposite station
            # receives no training banks and uses the first station's weights.
            hits = observe(np.array(state, dtype=complex), port, HELD, generator)
            estimate = decode(hits, weights, HELD)
            if (abs(estimate-truth) > halfwidth or
                    abs(estimate-local_read) > halfwidth+local_halfwidth):
                raise ArithmeticError(f"The exterior reading disagrees with the source for {name} at {owner}")
            panel[str(owner)] = dict(arrivals=hits, energy=enclosure(estimate-halfwidth, estimate+halfwidth))
        held[name] = panel
    return dict(neutral_basis=basis, actions=list(map(int, c["actions"])),
                receiver=c["receiver"], withheld_receiver=c["paired_receiver"], seeds=list(SEEDS),
                copies_per_bank=dict(training=TRAIN, validation=VALIDATE, held=HELD),
                training=train, validation=validation, weights=list(map(str, weights)),
                coefficient_l1_upper=enclosure(0, l1)[1],
                maximum_validation_residual=enclosure(0, residual)[1],
                all_inputs_energy_bias_upper=enclosure(0, bound)[1],
                any_one_held_input_halfwidth=enclosure(0, halfwidth)[1],
                cyclically_mislabelled_residual=enclosure(wrong_residual, wrong_residual),
                held=held)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    raw = (json.dumps(run(), indent=2, allow_nan=False)+"\n").encode()
    output = HERE/"counts.json"
    if args.verify:
        if output.read_bytes() != raw:
            raise SystemExit("The passive calibration or held counts differ from the receipt")
    else:
        output.write_bytes(raw)
