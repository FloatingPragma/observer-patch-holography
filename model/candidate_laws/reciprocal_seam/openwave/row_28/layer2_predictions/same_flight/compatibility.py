"""Lift the booked current at each owner to transfers between physical ports."""

from collections import Counter
from fractions import Fraction
from itertools import pairwise
from math import prod

import networkx as nx

from model.executable_model.carrier import CELL_SEAMS
from tools.strict_json import load
from .....electric import CHARGE_THIRDS, ElectricField, swap_term
from ....row_29.finite_pulse import STEP, sides
from . import line, timing


def physical_layout(reserved):
    wiring = load(timing.WIRING)
    if wiring["manifestSHA256"] != line.MANIFEST:
        raise ValueError("Primitive routes use a different registered field chart")
    mouths = {}
    for edge in wiring["edges"]:
        a, b = edge["a"], edge["b"]
        mouths[a, b], mouths[b, a] = edge["port_a"], edge["port_b"]
    owners = sorted({a for a, _ in mouths})
    trees = {}
    anchors = {}
    for owner in owners:
        graph = nx.from_edgelist(CELL_SEAMS)
        graph.remove_nodes_from(reserved.get(owner, ()))
        anchor = min(graph)
        trees[owner] = nx.bfs_tree(graph, anchor, sort_neighbors=sorted).to_undirected()
        if any(p not in trees[owner] for (a, _), p in mouths.items() if a == owner):
            raise ValueError("A gateway is disconnected from the parked stock by a clock")
        anchors[owner] = owner, anchor
    internal = [((a, i), (a, j)) for a in owners for i, j in CELL_SEAMS]
    gateways = [((a, p), (b, mouths[b, a])) for (a, b), p in mouths.items() if a < b]
    return mouths, trees, anchors, internal + gateways


def inside(trees, owner, start, end):
    return [(owner, port) for port in nx.shortest_path(trees[owner], start, end)]


def primitive_loop(face, mouths, trees):
    # Each owner occurs once in this face. Use its rooted routing tree to
    # go directly from the incoming mouth to the outgoing mouth.
    vertices = []
    for i, owner in enumerate(face):
        source = mouths[owner, face[i-1]]
        target = mouths[owner, face[(i+1) % len(face)]]
        vertices.extend(inside(trees, owner, source, target))
    return tuple(vertices)


def gram(faces):
    boundaries = []
    for face in faces:
        edges = Counter()
        for a,b in sides(face):
            edges[tuple(sorted((a,b)))] += 1 if a < b else -1
        boundaries.append(edges)
    return [[sum(n*y.get(k, 0) for k,n in x.items()) for y in boundaries] for x in boundaries]


def private_odd_line(trace, incidence):
    """Five readings at one tap remove the two mirror-even modes of its chart."""
    diagonal = incidence[0][0]
    coupling = incidence[0][1]
    if incidence != [[diagonal, coupling, 0], [coupling, diagonal, coupling], [0, coupling, diagonal]]:
        raise ValueError("The primitive route does not implement a mirror-symmetric field triple")
    centre = 2-STEP**2*diagonal
    split = 2*STEP**4*coupling**2
    held = []
    for column in zip(*trace, strict=True):
        x = list(map(Fraction, column))
        y = [(x[n-2]+x[n+2]-2*centre*(x[n-1]+x[n+1])+(2+centre**2-split)*x[n])/(-split)
             for n in range(2,len(x)-2)]
        if not any(y):
            held.append(None)
            continue
        if not y[1]:
            raise ValueError("The primitive phase calibration has zero centre amplitude")
        observed = (y[2]+y[0])/(2*y[1])
        if 2*observed != centre or any(y[i+2]+y[i] != 2*observed*y[i+1] for i in range(1,len(y)-2)):
            raise ValueError("Held primitive seam readings disagree with the calibrated line")
        held.append(str(observed))
    return held


def plan_swaps(preparation, weight, frame):
    """Compile each logical booking onto physical stocks at the storage ports."""
    if weight not in (-1, 1):
        raise ValueError("A booked circuit uses one signed traversal")
    _, keys, _, _, _, (_, _, routes, _) = line.layout()
    mouths, trees, anchors, _ = frame
    approach, rim = routes[keys[preparation]]
    if weight < 0:
        rim = (rim[0], *reversed(rim[1:]))
    tour = approach + list((*rim[1:], rim[0])) + list(reversed(approach[:-1]))
    word = []
    for a,b in pairwise(tour):
        left = inside(trees, a, anchors[a][1], mouths[a,b])
        right = inside(trees, b, mouths[b,a], anchors[b][1])
        path = list(pairwise(left+right))
        # Forward, then retrace all but the last swap. This interchanges
        # just the two storage labels and restores all intermediate stocks.
        word.append((a, b, tuple(path + list(reversed(path[:-1])))))
    return word


def route_arm(preparation, weight, frame, reserved):
    chart, keys, _, taps, _, (parked, stocks, routes, _) = line.layout()
    mouths, trees, anchors, edges = frame
    faces = [chart.faces[key] for key in keys]
    lifted = [primitive_loop(face, mouths, trees) for face in faces]
    # Linear flux/current differences around the same parked stock and
    # exterior field. Only sixteen enrolled gateway fluxes change in this chart.
    field = ElectricField(edges, faces=lifted)
    labels = {a: 0 for edge in edges for a in edge}
    for owner, anchor in anchors.items():
        labels[anchor] = stocks[owner]
    initial = labels.copy()
    logical = {owner: stocks[owner] for owner in anchors}
    transfers = Counter()
    gate_current = Counter()
    clock_ports = {(owner, port) for owner, tips in reserved.items() for port in tips}
    plans = plan_swaps(preparation, weight, frame)
    for a,b,word in plans:
        logical_term = swap_term(logical[a], logical[b])
        logical[a], logical[b] = logical_term.left, logical_term.right
        gate_current[tuple(sorted((a,b)))] += (1 if a<b else -1)*logical_term.flux
        for p,q in word:
            if p in clock_ports or q in clock_ports:
                raise ValueError("Charged routing touches a live material clock port")
            term = swap_term(labels[p], labels[q], field.read(p,q))
            field.apply_term(p, q, term)
            labels[p], labels[q] = term.left, term.right
            transfers["internal" if p[0] == q[0] else "gateway"] += 1
        if any(labels[v] != logical[owner] for owner,v in anchors.items()):
            raise ValueError("Primitive transposition changed a stored material reading")
        charge = {v: CHARGE_THIRDS[label]-CHARGE_THIRDS[initial[v]] for v, label in labels.items()}
        if any(q != charge[v] for v,q in field.divergence().items()):
            raise ValueError("Primitive transfer violates local Gauss balance relative to parking")
        for (u,v), port in mouths.items():
            if u < v and field.read((u,port),(v,mouths[v,u])) != gate_current[u,v]:
                raise ValueError("Primitive and owner currents disagree on an enrolled gateway")
    if labels != initial:
        raise ValueError("The launch did not return every primitive stock to its parked port")
    active = {tuple(sorted((p,q))) for p,q in sides(lifted[preparation])}
    for edge in edges:
        if bool(field.read(*edge)) != (tuple(sorted(edge)) in active):
            raise ValueError("The booked path leaves flux outside its intended primitive circuit")
    native = line.prepare_wave(chart, parked, stocks, routes, {keys[preparation]: weight})
    for a,b in chart.edges:
        if native.read(a,b)-parked.read(a,b) != (1 if a<b else -1)*gate_current[tuple(sorted((a,b)))]:
            raise ValueError("Lifted launch misses an original field source record")

    tap_ports = [((a,mouths[a,b]), (b,mouths[b,a])) for a,b in taps]
    initial_curls = [str(sum(field.read(*edge) for edge in sides(rim))) for rim in lifted]
    trace = []
    for _ in range(12):
        before = [field.read(*t) for t in tap_ports]
        field.step(STEP)
        trace.append([str(field.read(*tap)-value) for tap, value in zip(tap_ports,before,strict=True)])
    return {"owner_tour": [plans[0][0], *(b for _,b,_ in plans)], "signed_turn": weight,
            "primitive_swaps": dict(transfers),
            "changed_primitive_seams": len(active), "initial_primitive_curls": initial_curls,
            "primitive_private_tap_increments": trace,
            "primitive_private_odd_cosines": private_odd_line(trace, gram(lifted))}


def result():
    chart, keys, _, _, _, _ = line.layout()
    reserved = {owner: timing.chip(owner)[0] for owner in
                (timing.SOURCE, timing.RECEIVER, timing.SECOND_RECEIVER)}
    frame = physical_layout(reserved)
    faces = [chart.faces[key] for key in keys]
    loops = [primitive_loop(face, frame[0], frame[1]) for face in faces]
    arms = [route_arm(which, sign, frame, reserved) for which in (0,1,2) for sign in (-1,1)]
    base, lifted = gram(faces), gram(loops)
    if base == lifted:
        raise ValueError("The registered primitive-field refinement control has lost its contrast")
    return {"reserved_clock_ports": {str(owner):list(ports) for owner,ports in reserved.items()},
            "independent_clock_tip_basis_words": prod(map(len,reserved.values())),
            "native_owner_edges": len(frame[0])//2, "owners": len(frame[1]),
            "owner_face_gram": base, "lifted_face_gram": lifted,
            "primitive_faces_owner_and_port": loops, "booked_circuits": arms}
