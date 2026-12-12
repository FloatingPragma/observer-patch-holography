"""Operate both charge switches separately and together with a finite stock supplier."""

import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import pairwise
import json
from pathlib import Path

import sympy as sp

from ....electric import CHARGE_THIRDS, ElectricField, swap_term
from . import conjugate as c


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "reservoir.json"
ENROLLMENT = "ceadc65ccf5ecddb10b0c4d74b8270d875116f25f8c075df2a576d2b36b5467e"
TREE = (1557806857, 1557806862, 1557806863, 1557806861, 1557806853, 1557806898)
MOVED = (1557806859, 1557806858, 1557806905, 1557806910, 1557806898, 1557806853)
ARMS = {"reference": (0, 0), "negative": (1, 0), "positive": (0, 1), "both": (1, 1)}


def endpoint_swap(path):
    """Transpose the endpoints by full swaps and restore each intermediate stock."""
    forward = list(pairwise(path))
    return forward + [(j, i) for i, j in reversed(forward[:-1])]


def schedule(tree, seats):
    left = (c.ACTIVE[0], TREE[0])
    right = (c.ACTIVE[2], 1557806886, 1557806887, 1557806884, 1557806904, 1557806856, MOVED[0])
    if tree == TREE:
        right += (tree[0],)
    elif tree == MOVED:
        left += (tree[0],)
    else:
        raise ValueError("Unregistered attachment")
    i, j = seats
    return (endpoint_swap(left + tree[1:i+1]), endpoint_swap(right + tree[1:j+1]),
            endpoint_swap(tree[i:j+1]))


def supplier(tree, seats, lower_flags):
    labels = {tree[i]: c.WEAK_DOWN if occupied else c.WEAK_UP
              for i, occupied in zip(seats, lower_flags, strict=True)}
    labels.update(zip((x for x in tree[1:] if x not in labels), (1, 2, 3), strict=True))
    # Each bridge separates its entire suffix. Positive means outward at the near end.
    field = {}
    charge = 0
    for a, b in reversed(list(pairwise(tree))):
        charge += CHARGE_THIRDS[labels[b]]
        field[a, b] = F(-charge)
    return labels, field, charge


def electric_energy(field):
    return sum(x*x for x in field.values()) / 36


def prepare(device, tree, seats, negative, positive):
    # Negative issues a lower, positive absorbs one. A final transposition
    # controlled by the negative setting restores the doubly used supplier.
    flags = (1-negative, positive)
    labels, tail, charge = supplier(tree, seats, flags[::-1] if negative else flags)
    word = (c.WEAK_DOWN if negative else c.WEAK_UP, c.WEAK_DOWN,
            c.WEAK_UP if positive else c.WEAK_DOWN, c.WEAK_UP)
    labels.update(c.stocks(word))
    for x in device.sites:
        labels.setdefault(x, c.VACANT)
    q = c.charges(device.sites, labels)
    q[device.sites.index(tree[0])] += charge
    e = device.d.T * device.potentials * q[:-1, :]
    c.require(device.d * e == q, "Source and supplier disagree on the boundary current")
    field = dict(zip(device.edges, map(F, e), strict=True)) | {k: tail[k] for k in pairwise(tree)}
    return labels, field


def terminal_energy(device, field):
    """Reconstruct the face means from the next free electric records."""
    e = sp.Matrix([field.read(*k) for k in device.edges])
    field.step()
    future = sp.Matrix([field.read(*k) for k in device.edges])
    cmat = device.c
    magnetic = (cmat.T*cmat).inv()*cmat.T*(future-e)/c.H
    c.require(future-e == c.H*cmat*magnetic, "Electric readings violate the field step")
    return F((future.dot(future)+magnetic.dot(magnetic-c.H*cmat.T*future))/36)


def deposit(device, tree, seats, negative, positive):
    labels, initial = prepare(device, tree, seats, 0, 0)
    expected, static = prepare(device, tree, seats, negative, positive)
    counts = Counter(labels.values())
    field = ElectricField(list(initial), initial, faces=device.chart["faces"])
    currents = []
    for block, active in zip(schedule(tree, seats), (negative, positive, negative), strict=True):
        for i, j in block:
            shift = 0
            if active:
                term = swap_term(labels[i], labels[j], field.read(i, j))
                c.require(term.amplitude == 1, "The booked exchange is not deterministic")
                shift = term.flux - field.read(i, j)
                field.apply_term(i, j, term)
                labels[i], labels[j] = term.left, term.right
            c.require(field.read(j, i) == -field.read(i, j), "Inconsistent reciprocal field")
            currents.append(int(shift))
            field.step()
            c.require(field.divergence() == {x: CHARGE_THIRDS[t] for x, t in labels.items()},
                      "Unbalanced stock after a comparison")
    c.require(labels == expected and Counter(labels.values()) == counts,
              "Supplier or spectator was left in the wrong word")
    # Wait seven readings on matched replicas. The static component is removed
    # by the local decoder, independent of the desired arm's static solution.
    final = {edge: field.read(*edge) for edge in initial}
    far = [field.read(*c.PROBE)]
    chart_reading = terminal_energy(device, field)
    for _ in range(device.meter.samples-1):
        far.append(field.read(*c.PROBE))
        field.step()
    radiation = F(device.meter.energy(far))/18
    c.require(all(final[e] == static[e] for e in pairwise(tree)),
              "Extra radiative degree of freedom on a bridge")
    contact = sum(map(F, c.readings(labels)))
    charge_cost = electric_energy({edge: final[edge] for edge in pairwise(tree)})
    electric = chart_reading - radiation
    c.require(electric == electric_energy({edge: static[edge] for edge in device.edges}),
              "The far readings do not recover the static cost")
    return dict(
        active=[labels[i] for i in c.ACTIVE], supplier=[labels[i] for i in tree[1:]],
        writes_thirds=currents, terminal_field_thirds=list(map(str, final.values())),
        receiver_thirds=list(map(str, far)), radiation=str(radiation),
        material=str(contact), chart_electric=str(electric), supplier_electric=str(charge_cost),
        static_total=str(contact + electric + charge_cost),
        deposited_total=str(contact + chart_reading + charge_cost),
    )


def changes(cost):
    a = cost["negative"] - cost["reference"]
    b = cost["positive"] - cost["reference"]
    together = cost["both"] - cost["reference"]
    return {"negative": str(a), "positive": str(b), "both": str(together),
            "interaction": str(together-a-b)}


def run(device, ranks, tree, seats):
    arms = {name: deposit(device, tree, seats, *settings) for name, settings in ARMS.items()}
    supplier_cost = {name: F(row["supplier_electric"]) for name, row in arms.items()}
    restored = electric_energy(supplier(tree, seats, (0, 1))[1])
    c.require(restored == supplier_cost["reference"] == supplier_cost["both"],
              "The baseline supplier orientations have unequal cost")
    deposited = {name: F(row["deposited_total"]) for name, row in arms.items()}
    static = {name: deposited[name] - F(row["radiation"]) for name, row in arms.items()}
    stripped = {name: static[name]-supplier_cost[name] for name in arms}
    changed = {name: stripped[name]-F(row["material"])/2 for name, row in arms.items()}
    mean_charge_cost = (supplier_cost["negative"] + supplier_cost["positive"])/2
    return dict(
        tree=list(tree), supplier_distances=list(seats),
        enrollment_ranks=[ranks[tuple(sorted(e))] for e in pairwise(tree)],
        supplier_linear_cost=str(supplier_cost["positive"] - mean_charge_cost),
        supplier_quadratic_cost=str(mean_charge_cost - restored),
        deposited_changes=changes(deposited), static_changes=changes(static),
        chart_changes=changes(stripped), chart_half_exchange=changes(changed), arms=arms,
    )


def report():
    device = c.Device()
    tape = c.checked(HERE.parent / "charged_recoil_grating/closed-enrollment.json", ENROLLMENT)
    c.require(tape["manifest_sha256"] == device.chart["manifestSHA256"], "Different enrollment")
    ranks = {tuple(sorted((i, j))): r for i, j, _, _, r, *_ in
             tape["oriented_gates_owner_peer_slots_rank_receipts_flux"] if r > 0}
    return dict(
        run=device.chart["run"], manifest_sha256=tape["manifest_sha256"],
        wiring_sha256=c.WIRING_SHA256, enrollment_sha256=ENROLLMENT,
        acquisition="Computed swaps and receiver means on three commissioned bookings.",
        chart_edges=[list(e) for e in device.edges], receiver=list(c.PROBE),
        outer=run(device, ranks, TREE, (1, 5)), inner=run(device, ranks, TREE, (2, 4)),
        moved=run(device, ranks, MOVED, (1, 5)),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true")
    write = parser.parse_args().write
    text = json.dumps(report(), indent=2, allow_nan=False) + "\n"
    if write:
        RECEIPT.write_text(text, encoding="utf-8", newline="\n")
    elif text != RECEIPT.read_text(encoding="utf-8"):
        raise ValueError("Four-arm reservoir result differs")
