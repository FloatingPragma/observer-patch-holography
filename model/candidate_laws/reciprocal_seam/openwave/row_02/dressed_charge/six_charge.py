"""Coherent exchange on the two weak doublets of a negatively charged enclosure."""

import argparse
from fractions import Fraction as F
from itertools import permutations
import json
from math import acos
from pathlib import Path

import numpy as np

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from . import echo, path_clock

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "six-charge.json"
PREFIX = 1557800000
HUB = 6857
TIPS = (6150, 6862, 6859)
INNER = (6151, 6863, 6858)
OUTER = (6148, 6861, 6905)
FAR = (6192, 6853, 6910)
ARMS = list(zip(TIPS, INNER, OUTER, FAR))
EDGES = [(x, y) for arm in ARMS for x, y in zip((HUB, *arm), arm)]
INSIDE = (HUB, *TIPS, *INNER)
I = np.eye(3)


def background(charged, far, colours):
    labels = dict(zip(INNER, colours))
    for i, (x, y) in enumerate(zip(OUTER, FAR), 1):
        labels[x] = i if charged and not far else 0
        labels[y] = i if charged and far else 0
    labels[HUB] = 0
    return labels


def word(k, charged, far=False, colours=(1, 2, 3)):
    labels = background(charged, far, colours)
    for j, tip in enumerate(TIPS):
        labels[tip] = 4 if (j == k) == charged else 5
    return labels


def field(labels):
    """Outward thirds on the cut separating each subtree from the hub."""
    if sum(CHARGE_THIRDS[x] for x in labels.values()):
        raise ValueError("Uncompensated tree")
    return {(x, y): -sum(CHARGE_THIRDS[labels[s]] for s in arm[i:])
            for arm in ARMS for i, (x, y) in enumerate(zip((HUB, *arm), arm))}


def booking(labels, x, y, term=None):
    before = field(labels)
    if term is None:
        term = swap_term(labels[x], labels[y])
    labels[x], labels[y] = term.left, term.right
    if (x, y) in before:
        before[x, y] += term.flux
    else:
        before[y, x] -= term.flux
    if before != field(labels):
        raise ValueError("Nonreciprocal material or field history")
    return sum(t*t for t in before.values())


def source(charged, far, colours):
    labels = background(charged, far, colours)
    a, b, c = TIPS
    labels.update({a: 0, INNER[0]: 6, b: colours[0], c: 5 if charged else 4})
    return labels


def colour_paths(charged, far, hub):
    """Permute three colour owners with identical contemporaneous field writes."""
    _, b, c = TIPS
    _, second, third = INNER
    owners = (b, second, third)
    original = source(charged, far, (1, 2, 3))
    original[HUB] = hub
    routes = [(b, second), (b, HUB, c, third), (b, second)]
    for bits in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0), (0, 1, 1), (1, 1, 1)):
        state = original.copy()
        history = [field(state)]
        for take, route in zip(bits, routes):
            out = list(zip(route, route[1:]))
            for pair in out[:-1]+[out[-1] if take else None]+out[-2::-1]:
                if pair:
                    booking(state, *pair)
                history.append(field(state))
        order = tuple(state[x] for x in owners)
        if state != {**original, **dict(zip(owners, order))}:
            raise ValueError("Spectator disturbed by colour selector.")
        yield order, (-1)**sum(bits), history


def colour_filter(charged, far):
    """Sign and trivial projections on a uniform six-branch control."""
    orders = list(permutations((1, 2, 3)))
    records = None
    for hub in (0, 4):
        branches = list(colour_paths(charged, far, hub))
        if sorted(row[0] for row in branches) != orders:
            raise ValueError("The controller did not address all colour orders.")
        signs = np.zeros(6)
        for order, sign, history in branches:
            if records is None:
                records = history
            if history != records or history[-1] != history[0]:
                raise ValueError("The colour selector left a field distinction.")
            signs[orders.index(order)] = sign
        # The two generating transpositions act directly on the final colour owners.
        for i in (1, 2):
            for order, sign in zip(orders, signs):
                exchanged = list(order)
                exchanged[0], exchanged[i] = order[i], order[0]
                if signs[orders.index(tuple(exchanged))] != -sign:
                    raise ValueError("The herald is not antisymmetric.")
    return dict(records=len(records)-1, sign_herald=str(F(int(signs @ signs), 36)),
                even_herald=str(F(6, 36)), sign_control_inner_product=int(sum(signs)))


def load(charged, far, colours):
    labels = source(charged, far, colours)
    a, b, _ = TIPS
    route = [(INNER[0], a), (a, HUB), (HUB, b), (a, HUB), (INNER[0], a)]
    raw, aligned = [], []
    for strict in repair_terms(0, 6):
        state = labels.copy()
        cost = booking(state, a, INNER[0], strict)
        cost += sum(booking(state, i, j) for i, j in route)
        tip = strict.left - 4
        if state != word(tip if charged else 1-tip, charged, far, colours):
            raise ValueError("The charged pair did not arrive on the first two tips.")
        if strict.amplitude != F(1-2*tip, 2):
            raise ValueError("The strict relative sign changed.")
        raw.append(cost)
        # Hold the displaced stock for six or fourteen field steps, counting
        # the initial swap. Return it before interrogating pair parity.
        hold, steps = (b, 6) if charged else (a, 14)
        cost += steps * booking(state, HUB, hold)
        cost += booking(state, HUB, hold)
        aligned.append(cost)
    if len(set(aligned)) != 1:
        raise ValueError("A relative electric phase survives the loader.")
    delta = (raw[1] - raw[0])/108
    return dict(raw=raw, uncorrected_odd_probability=float(np.cos(delta/2)**2),
                records=7+steps, common_phase_numerator=aligned[0])


def exchange(charged, far, i, j, swap, balance=True):
    """Propagate every column including the withhold arm of the parity meter."""
    x, y = TIPS[i], TIPS[j]
    others = [tip for tip in TIPS if tip != x] if balance else []
    pad = [(HUB, tip) for tip in others for _ in range(2)]
    columns, phases = [], []
    for k in range(3):
        state = word(k, charged, far)
        cost = 0
        for pair in pad + [(HUB, x), (HUB, y) if swap else None, (HUB, x)] + pad:
            if pair is None:
                cost += sum(t*t for t in field(state).values())
            else:
                cost += booking(state, *pair)
            if sum(CHARGE_THIRDS[state[s]] for s in INSIDE) != (-3 if charged else 0):
                raise ValueError("The charge left its receiving enclosure.")
        dest = next(l for l in range(3) if state == word(l, charged, far))
        columns.append(I[:, dest])
        phases.append(cost)
    return np.array(columns).T, phases


def operators(charged, far):
    matrices, phases = [], []
    for i, j in ((0, 1), (1, 2), (2, 0)):
        for swap in (False, True):
            matrix, numerators = exchange(charged, far, i, j, swap)
            phases.extend(numerators)
            if swap:
                matrices.append(matrix)
            else:
                np.testing.assert_array_equal(matrix, I)
    if len(set(phases)) != 1:
        raise ValueError("The controller left a path or label dependent phase.")
    return matrices, phases[0]


def loop_and_orders(matrices):
    a, b, c = matrices
    odd = [(I-p)/2 for p in matrices]
    prepared = (I[:, 0]-I[:, 1])/np.sqrt(2)
    symmetric = np.ones(3)/np.sqrt(3)
    doublet = I-np.outer(symmetric, symmetric)
    energy = sum(odd)
    np.testing.assert_allclose(energy, 1.5*doublet, atol=1e-14)
    loop = odd[0] @ odd[2] @ odd[1]
    cycle = a @ b
    np.testing.assert_array_equal(np.linalg.matrix_power(cycle, 3), I)

    def minus_effect(v):
        diff = (a @ v - v @ a)/2
        return diff.conj().T @ diff

    # A parity-controlled phase, followed by uncomputation, changes the
    # second comparison axis. Its angle is supplied by the control.
    tilt = acos(1/3)
    rotate = I + (np.exp(1j*tilt)-1)*odd[2]
    turned = rotate @ b @ rotate.conj().T
    np.testing.assert_allclose(minus_effect(b), .75*doublet, atol=1e-14)
    np.testing.assert_allclose(minus_effect(turned), doublet, atol=1e-14)
    return dict(
        pair_odd_probabilities=[float(prepared @ p @ prepared) for p in odd],
        doublet_energy_in_gain_units=float(prepared @ energy @ prepared),
        symmetric_energy_in_gain_units=float(symmetric @ energy @ symmetric),
        ordered_odd_projection_amplitude=float(prepared @ loop @ prepared),
        ordered_odd_survival=float(np.linalg.norm(loop @ prepared)**2),
        three_cycles_return=float(prepared @ np.linalg.matrix_power(cycle, 3) @ prepared),
        bare_order_minus=float(prepared @ minus_effect(b) @ prepared),
        supplied_tilt=tilt,
        tilted_order_minus=float((prepared @ minus_effect(turned) @ prepared).real),
    )


def run():
    w, _, _ = path_clock.source()
    sites = {x+PREFIX for edge in EDGES for x in edge}
    induced = [tuple(e) for e in w["edges"] if all(x in sites for x in e)]
    if sorted(induced) != sorted(tuple(sorted((x+PREFIX, y+PREFIX))) for x, y in EDGES):
        raise ValueError("The declared tree differs from the enrolled subgraph.")
    rows = []
    for charged, far in ((False, False), (True, False), (True, True)):
        deliveries = [load(charged, far, colours) for colours in permutations((1, 2, 3))]
        if any(d != deliveries[0] for d in deliveries):
            raise ValueError("Loader distinguishes inner colour permutations.")
        stationary = [sum(t*t for t in field(word(i, charged, far)).values()) for i in range(3)]
        if len(set(stationary)) != 1:
            raise ValueError("Placement-dependent electric splitting.")
        matrices, phase = operators(charged, far)
        rows.append(dict(
            enclosed_thirds=-3 if charged else 0, outer_compensators=far,
            field_energy=str(F(stationary[0], 36)),
            colour=colour_filter(charged, far),
            loading=deliveries[0], comparison_phase_numerator=phase,
            readings=loop_and_orders(matrices),
        ))
    return dict(run=w["run"], manifest_sha256=w["manifest_sha256"],
                hub=HUB+PREFIX, arms=[[i+PREFIX for i in arm] for arm in ARMS],
                phase_denominator=108, panels=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    else:
        echo.verify(result, json.loads(RECEIPT.read_bytes()))
