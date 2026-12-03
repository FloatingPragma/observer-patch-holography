"""Separate voltage, stationary circulation and free face response on the Level 202 camera."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import networkx as nx
import numpy as np
from sympy import Matrix

from ...electric import SHARP_STOCKS, VACANT, repair_terms, swap_term
from ..receipts import matches
from ..row_04.phase_domain import APERTURE_SHA256, chart, enrolled_hexagons, require
from model.experiments.joined_seam.replay import WEAK_DOWN, WEAK_UP


HERE = Path(__file__).resolve().parent
CAMERA = HERE.parent / "row_04/phase-aperture.json"
SCALE = 10**6


def plane_cycles(graph):
    """Return all bounded face walks, dropping one arbitrary region per component."""
    planar, embedding = nx.check_planarity(graph)
    require(planar, "Camera has no plane cycle presentation")
    visited = set()
    cycles = []
    for component in nx.connected_components(graph):
        regions = []
        for node in sorted(component):
            for peer in embedding[node]:
                if (node, peer) not in visited:
                    regions.append(embedding.traverse_face(node, peer, visited))
        if regions:
            regions.pop(max(range(len(regions)), key=lambda i: len(regions[i])))
            cycles.extend(regions)
    return cycles


def boundary_matrix(index, loops):
    matrix = np.zeros((len(index), len(loops)), dtype=int)
    for column, loop in enumerate(loops):
        for a, b in zip(loop, loop[1:] + loop[:1], strict=True):
            # A plane boundary walk can traverse a bridge in both directions.
            matrix[index[tuple(sorted((a, b)))], column] += 1 if a < b else -1
    return matrix


def projected_norms(boundary, currents):
    """Compute ||P j||² exactly for each launch, with P projecting onto im(boundary)."""
    gram = boundary.T @ boundary
    require(gram.shape[0] > 0, "Empty cycle basis")
    curls = boundary.T @ currents
    # Disconnected sets of faces have disjoint Gram blocks. Solving each block
    # also certifies that all its boundary columns are linearly independent.
    energy = [Fraction() for _ in range(currents.shape[1])]
    for block in nx.connected_components(nx.from_numpy_array(gram)):
        indices = sorted(block)
        gram_block = Matrix(gram[np.ix_(indices, indices)].tolist()).to_DM()
        rhs = Matrix(curls[indices].tolist()).to_DM()
        numerators, denominator = gram_block.solve_den(rhs, method="rref")
        require(denominator != 0 and gram_block * numerators == rhs.mul(denominator),
                "The exact cycle projection missed its signed currents")
        coefficients = numerators.to_Matrix()
        for j in range(len(energy)):
            numerator = sum(int(curls[i, j]) * int(coefficients[k, j])
                            for k, i in enumerate(indices) if curls[i, j])
            energy[j] += Fraction(numerator, int(denominator))
    return energy


def route_current(index, gateway, donor=None, receiver=None):
    """Use both native birth signs and the same vacant-receiver booking on both arms."""
    a, b, _, first, second, outward = gateway
    birth = repair_terms(SHARP_STOCKS[first & 3], SHARP_STOCKS[second & 3])
    require(any(t.flux == outward for t in birth), "Archived sharp outcome misses the native birth")
    words = {}
    for term in birth:
        word = {index[a, b]: term.flux}
        if donor is not None:
            stock = term.left if donor == a else term.right
            swap = swap_term(stock, VACANT)
            word[index[tuple(sorted((donor, receiver)))]] = swap.flux if donor < receiver else -swap.flux
        require(words.setdefault(term.left, word) == word, "Collar changes the sharp launch reading")
    upper, lower = words[WEAK_UP], words[WEAK_DOWN]
    current = np.zeros(len(index), dtype=int)
    for i, reading in upper.items():
        delta = reading - lower[i]
        require(delta in (-3, 3), "Expected one signed charge unit")
        current[i] = delta // 3
    return current


def first_repair_with_early_vacancy(schedule, birth, receiver):
    """Replay the ordinary material contacts with the intended receiver vacant from the start."""
    a, b, _, first, second, _ = birth
    stocks = {a: SHARP_STOCKS[first & 3], b: SHARP_STOCKS[second & 3], receiver: VACANT}
    for p, q, rank, *_ in schedule:
        # All other sites carry singles. Replacing neutral singles by the
        # three held colour thirds required by Gauss leaves this guard unchanged.
        pair = stocks.get(p, WEAK_UP), stocks.get(q, WEAK_UP)
        terms = repair_terms(*pair)
        if terms[0].collar is not None:
            require(all({t.left, t.right} == {WEAK_UP, WEAK_DOWN} for t in terms),
                    "The first strict contact must consume the only double on every arm")
            return [p, q, rank]
        term, = terms
        require((term.left, term.right, term.amplitude) == (*pair, 1),
                "Material changed before the first strict comparison")
    raise ValueError("The scheduled birth was never reached")


def panel(camera, radius):
    census = chart(camera, radius)
    sites = {p for p, ring in camera["sites"] if ring <= radius}
    gateways = {(a, b): (a, b, rank, first, second, outward)
                for a, b, rank, first, second, outward in camera["gateways"]
                if a in sites and b in sites and rank is not None}
    schedule = sorted(gateways.values(), key=lambda g: (g[2], g[0], g[1]))
    appointments = [(p, rank) for a, b, rank, *_ in schedule for p in (a, b)]
    require(len(appointments) == len(set(appointments)), "Simultaneous ordinary services share a station")
    graph = nx.Graph()
    graph.add_nodes_from(sorted(sites))
    graph.add_edges_from(gateways)
    index = {edge: i for i, edge in enumerate(gateways)}
    cycles = plane_cycles(graph)
    components = nx.number_connected_components(graph)
    require(len(cycles) == len(index) - len(sites) + components, "Incomplete cycle basis")
    faces = enrolled_hexagons({p: set(graph[p]) for p in graph})
    active = boundary_matrix(index, faces)
    full = boundary_matrix(index, cycles)
    require(np.max(np.abs(active.T @ active).sum(axis=1)) <= 12, "Uncertified free step")

    sources, launches = [], []
    early_vacancies = Counter()
    for birth in census["births"]:
        a, b = birth["source"]
        gateway = gateways[a, b]
        routes = [(None, None)] + [(donor, receiver) for donor, receiver, _ in birth["booked"]]
        for donor, receiver in routes:
            path = [a, b] if donor is None else ([receiver, a, b] if donor == a else [a, b, receiver])
            native = route_current(index, gateway, donor, receiver)
            expected = np.zeros(len(index), dtype=int)
            for start, end in zip(path, path[1:]):
                expected[index[tuple(sorted((start, end)))]] = 1 if start < end else -1
            require(np.array_equal(native, expected), "Native field and path orientation disagree")
            record = {"birth": [a, b], "rank": gateway[2], "path": path}
            if receiver is not None:
                first = first_repair_with_early_vacancy(schedule, gateway, receiver)
                preempted = first[:2] != [a, b]
                if preempted:
                    require(first[2] < gateway[2] and receiver in first[:2],
                            "Unrelated contact preempted the intended repair")
                record["earlier_repair_if_receiver_already_vacant"] = first if preempted else None
                early_vacancies["earlier_repair" if preempted else "named_birth"] += 1
            sources.append(record)
            launches.append(native)

    currents = np.column_stack(launches)
    total_cycle = projected_norms(full, currents)
    propagating = projected_norms(active, currents)
    counts = {"ordinary": Counter(), "booked": Counter()}
    for record, current, cycle, face in zip(sources, launches, total_cycle, propagating, strict=True):
        gradient = int(current @ current) - cycle
        harmonic = cycle - face
        require(gradient > 0 and harmonic >= 0 and face >= 0, "Invalid orthogonal split")
        label = "nonzero_loop_sum" if harmonic else "gradient_voltage"
        category = "ordinary" if len(record["path"]) == 2 else "booked"
        counts[category][label] += 1
        record.update(stationary=label, face_response=bool(face),
                      squared_norm_floor_millionths=[int(x*SCALE) for x in (gradient, harmonic, face)])
    totals = {kind: {k: counts[kind][k] for k in ("gradient_voltage", "nonzero_loop_sum")}
              for kind in counts}
    return {"radius": radius, "owners": len(sites), "enrolled_seams": len(index),
            "components": components, "independent_cycles": len(cycles), "active_faces": len(faces),
            "harmonic_dimension": len(cycles)-len(faces), "counts": totals,
            "receiver_vacant_before_primary": dict(early_vacancies), "launches": sources}


def result():
    raw = CAMERA.read_bytes()
    require(sha256(raw).hexdigest() == APERTURE_SHA256, "Different Level 202 camera")
    camera = json.loads(raw)
    return {"camera_sha256": APERTURE_SHA256, "run": camera["run"], "center": camera["center"],
            "norm_columns": ["Gauss gradient", "stationary circulation", "active face response"],
            "field_unit": "one whole electric charge", "panels": [panel(camera, r) for r in (8, 24)]}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    data = result()
    if args.verify:
        require(matches(HERE / "camera-electrostatics.json", data), "Different stationary fields")
        print([p["counts"] for p in data["panels"]])
    else:
        print(json.dumps(data, indent=2))
