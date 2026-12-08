"""Weigh coherent sources by routing their neutral partner before charge counting."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

import sympy as sp

from ...receipts import matches
from . import measure
from .source_patch import load_sources


OUTPUT = Path(__file__).with_name("coherent.json")


def overlaps(left, right):
    """Matrix of inner products between two lists of real, sparse receiver amplitudes."""
    return sp.Matrix([[sum(value * b.get(word, 0) for word, value in a.items())
                       for b in right] for a in left])


def receiver_effects(acts, sources, targets, gain):
    powers = [[{source: Q(1)} for source in sources]]
    for _ in range(3):
        powers.append([measure.propagate(acts, column, gain) for column in powers[-1]])
    effects = {}
    for target in targets:
        one, two, three = [
            [{word: value for word, value in column.items() if word[0][4] == target}
             for column in columns] for columns in powers[1:]
        ]
        mixed = overlaps(two, one)
        cubic = (mixed - mixed.T) / 2  # coefficient of i times t^3
        mixed = overlaps(three, one)
        quartic = overlaps(two, two) / 4 - (mixed + mixed.T) / 6
        effects[target] = (overlaps(one, one), cubic, quartic)
    return effects


def interpolate(samples, gain):
    """Coefficients of a degree-at-most-two effect from three exact evaluations."""
    lo, mid, hi = samples
    return (mid + gain*(hi-lo)/2 + gain**2*(hi+lo-2*mid)/2).applyfunc(sp.expand)


def matrix_strings(matrix):
    return [[str(value) for value in row] for row in matrix.tolist()]


def full_neutral_swap(words, a, b):
    """The full native exchange on one selected spoke, with the other bonds parked."""
    matrix = sp.zeros(len(words))
    for column, (positions, field) in enumerate(words):
        x = 4 if positions[3] == a else 0
        y = 4 if positions[3] == b else 0
        assert all(u not in (a, b) for label, u in enumerate(positions, 1) if label != 4)
        edge = tuple(sorted((a, b)))
        stored = next((f for u, v, f in field if (u, v) == edge), 0)
        incoming = stored if a < b else -stored
        action = measure.swap_term(x, y, incoming)
        assert (action.left, action.right, action.flux, action.amplitude) == (y, x, incoming, 1)
        moved = list(positions)
        if x or y:
            moved[3] = b if x else a
        row = words.index((tuple(moved), field))
        matrix[row, column] = 1
    return matrix


def run():
    if not __debug__:
        raise RuntimeError("Run unoptimized Python to verify the exact observer identities.")
    graph, variants, targets = load_sources()
    labels = ["park", *sorted((name for name in variants if name != "park"), key=int)]
    words = [variants[label] for label in labels]
    addresses = [word[0][3] for word in words]
    mouth = addresses.index(measure.BIRTH)
    side, other = [j for j in range(1, 4) if j != mouth]
    assert addresses[0] == measure.PARTNER and set(graph[addresses[0]]) == set(addresses[1:])
    acts = measure.generator(graph)
    assert all(word[0][4] == measure.ROOT and measure.ROOT not in targets for word in words)
    initial = [{word: Q(1)} for word in words]
    material = overlaps(initial, [measure.propagate(acts, column, 0) for column in initial])
    assert len({acts(word)[2] for word in words}) == 1

    gain = sp.Symbol("g", real=True)
    # Each projected amplitude needs a real swap. In its kth power of H the
    # spectator electric diagonal can therefore appear at most k-1 times.
    # The complete quartic effect has degree at most two in the common gain.
    samples = [receiver_effects(acts, words, targets, g) for g in (-1, 0, 1)]
    eye = sp.eye(4)
    zero = sp.zeros(4)
    fourth = []
    for target in targets:
        assert all(sample[target][0] == eye/4 and sample[target][1] == zero
                   for sample in samples)
        fourth.append(interpolate([sample[target][2] for sample in samples], gain))
    # The same-exposure ratios cancel the t² term, and the cubic effect is zero.
    # The square of the port-sum is t⁴/4 + o(t⁴) for every source density matrix.
    r = (4*(fourth[1]-fourth[2])).applyfunc(sp.expand)
    z = (4*(fourth[0]-fourth[1])).applyfunc(sp.expand)
    park = r[0, 0]
    step = sp.Rational(187, 8)
    leaf = (r - park*eye)/step
    assert leaf == eye[:, mouth]*eye[mouth, :]
    diagonal_prediction = 86*eye - 33*leaf
    missing = material - diagonal_prediction
    star = sp.zeros(4)
    for j in range(1, 4):
        star[0, j] = star[j, 0] = 1
    assert missing == -star/2
    # The tight worst-case bias is the extreme eigenvalue magnitude.
    x = sp.Symbol("x")
    assert missing.charpoly(x).as_expr() == x**4-3*x**2/4
    eta = sp.factor(z[0, mouth])
    coherence = eye[:, 0]*eye[mouth, :] + eye[:, mouth]*eye[0, :]
    assert sp.expand(eta - (33+gain)/24) == 0
    assert (z-sp.diag(*z.diagonal())-eta*coherence).applyfunc(sp.expand) == zero
    assert z[side, side] == z[other, other]

    # Address each leaf in turn with the same three receivers. To exchange two
    # leaves while fixing the park use the three full swaps along their spokes.
    # All four neutral alternatives have the same electric dressing.
    spokes = {j: full_neutral_swap(words, addresses[0], addresses[j]) for j in range(1, 4)}
    settings = {}
    total_population = zero.copy()
    total_z = zero.copy()
    for j in range(1, 4):
        route = eye if j == mouth else spokes[mouth]*spokes[j]*spokes[mouth]
        assert route*eye[:, 0] == eye[:, 0] and route.T*route == eye
        population = route.T*leaf*route
        assert population == eye[:, j]*eye[j, :]
        total_population += population
        total_z += route.T*z*route
        settings[j] = route
    p_park = eye-total_population
    diagonal_z_sum = 3*z[0, 0]*p_park + (z[mouth, mouth]+2*z[side, side])*total_population
    coherent_term = (total_z-diagonal_z_sum).applyfunc(sp.factor)
    assert (coherent_term-eta*star).applyfunc(sp.expand) == zero
    energy = diagonal_prediction - coherent_term/(2*eta)
    assert (energy-material).applyfunc(sp.cancel) == zero

    # Show why one setting cannot weigh every source, even with its third port.
    # More generally, omitting any one leaf leaves that real coherence invisible
    # in the other two settings. The parity pair has the same energy populations.
    witness = {}
    for j in range(1, 4):
        pair = [(eye[:, 0]+sign*eye[:, j])/sp.sqrt(2) for sign in (1, -1)]
        density_difference = pair[0]*pair[0].T - pair[1]*pair[1].T
        assert sp.trace(material*density_difference) == -1
        for k, route in settings.items():
            routed_difference = route*density_difference*route.T
            assert sp.trace(r*routed_difference) == 0
            assert sp.expand(sp.trace(z*routed_difference) - (2*eta if k == j else 0)) == 0
            if k != j:
                assert all(sp.trace(f*routed_difference) == 0 for f in fourth)
        if j == side:
            assert all(sp.trace(f*density_difference) == 0 for f in fourth)
            witness = dict(neutral_addresses=[addresses[0], addresses[j]],
                           plus_and_minus_material_energies=[
                               str((v.T*material*v)[0]) for v in pair],
                           matched_unrouted_arrival_orders=[2, 3, 4])
    # Independent held source has both real and imaginary coherences. Form
    # observer predictions and score them against the directly compressed native H.
    psi = sp.ones(4, 1)/2
    psi[mouth] = sp.I/2
    def average(matrix):
        return sp.expand((psi.H*matrix*psi)[0])
    readings = {j: [average(route.T*op.subs(gain, 1)*route) for op in (r, z)]
                for j, route in settings.items()}
    parked = park.subs(gain, 1)
    weights = {j: (readings[j][0]-parked)/step for j in readings}
    p0 = 1-sum(weights.values())
    diagonal_sum = (3*z[0,0]*p0+(z[mouth,mouth]+2*z[side,side])*(1-p0)).subs(gain, 1)
    recovered = 86-33*weights[mouth]-(sum(v[1] for v in readings.values())-diagonal_sum)/(2*eta.subs(gain, 1))
    assert recovered == average(material)
    return {
        "release": measure.RELEASE, "run": measure.RUN, "manifest_sha256": measure.MANIFEST,
        "neutral_basis_addresses": addresses, "charged_owner": measure.ROOT,
        "receiver_order": targets, "source_material_energy": matrix_strings(material),
        "common_electric_energy": str(acts(words[0])[2]),
        "arrival_quadratic": "I/4", "arrival_cubic": "0",
        "arrival_quartics": {str(u): matrix_strings(f) for u, f in zip(targets, fourth, strict=True)},
        "side_contrast_reference": str(park), "side_contrast_birth_weight": str(step),
        "third_port_ratio": matrix_strings(z), "coherence_gain": str(eta),
        "two_port_energy_remainder": matrix_strings(missing), "maximum_absolute_bias": "sqrt(3)/2",
        "unrouted_counterexample": witness, "exceptional_gain": -33,
        "held_superposition": {
            "basis_amplitudes": list(map(str, psi)), "electric_gain": 1,
            "routed_ratios_R_Z": {str(addresses[j]): list(map(str, pair)) for j, pair in readings.items()},
            "two_port_prediction": str(86-33*weights[mouth]),
            "recovered_energy": str(recovered), "independent_material_expectation": str(average(material)),
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="compare with the retained exact effects")
    args = parser.parse_args()
    result = run()
    if not args.verify:
        OUTPUT.write_bytes((json.dumps(result, indent=2)+"\n").encode())
    elif not matches(OUTPUT, result):
        raise SystemExit("The coherent source effects differ from the retained result.")
    else:
        print("Exact coherent-source weighing and false-positive controls passed.")
