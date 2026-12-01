"""Find and independently verify finite order embeddings in flat 2+1 and 3+1 spacetime.

The search uses fitted event coordinates. The certificate uses integer
coordinates and checks every pair against the published Hasse diagrams.
"""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize


def read_orders(path):
    data = gzip.decompress(path.read_bytes())
    return json.loads(data), sha256(data).hexdigest()


def order_matrix(arm, events):
    graph = nx.DiGraph()
    graph.add_nodes_from(events)
    graph.add_edges_from(arm["material_enrollment_covers"])
    index = {event: i for i, event in enumerate(events)}
    relation = np.zeros((len(events), len(events)), dtype=np.int8)
    for earlier, later in nx.transitive_closure_dag(graph).edges:
        i, j = index[earlier], index[later]
        relation[i, j], relation[j, i] = 1, -1
    return relation


def initial_positions(events, relation):
    roots = [e for e in events if e.startswith("p/")]
    ends = np.asarray([[int(a) for a in e.split("/")[1:]] for e in events[len(roots):]])
    adjacency = np.zeros((len(roots), len(roots)))
    adjacency[ends[:, 0], ends[:, 1]] = 1
    adjacency += adjacency.T.copy()
    laplacian = np.diag(adjacency.sum(axis=1)) - adjacency
    _, axes = eigh(laplacian, subset_by_index=[1, 3])
    xyz = axes / np.linalg.norm(axes, axis=1)[:, None]
    left, right = xyz[ends[:, 0]], xyz[ends[:, 1]]
    unit = np.median(np.linalg.norm(left - right, axis=1))
    coordinates = np.zeros((len(events), 4))
    coordinates[:len(roots), 1:] = xyz / unit
    coordinates[len(roots):, 1:] = (left + right) / (2 * unit)
    has_seam_parent = np.any(relation[len(roots):, len(roots):] == 1, axis=0)
    coordinates[len(roots):, 0] = np.where(has_seam_parent, 1.45, 0.60)
    return coordinates, len(roots)


def spacetime_slack(coordinates, first, second, order):
    difference = coordinates[second] - coordinates[first]
    distance = np.linalg.norm(difference[:, 1:], axis=1)
    time = difference[:, 0]
    ordered = order != 0
    slack = np.where(ordered, order * time - distance, distance - np.abs(time))
    return slack, difference, distance


def planar_start(points, root_count):
    """Initialize the planar fit by inversion near a gap in the spatial shell."""
    spatial = points[:, 1:]
    times = points[:, 0]
    radius = np.median(np.linalg.norm(spatial[:root_count], axis=1))
    count = 3000
    z = np.linspace(1-1/count, -1+1/count, count)
    angles = np.arange(count) * (np.pi * (3 - np.sqrt(5)))
    directions = np.column_stack((np.sqrt(1-z*z)*np.cos(angles), np.sqrt(1-z*z)*np.sin(angles), z))
    separation = np.linalg.norm(spatial[:, None, :] - radius*directions[None, :, :], axis=2)
    pole = directions[np.argmax(np.min(separation - np.abs(times[:, None]), axis=0))]
    offset = spatial - radius*pole
    denominator = np.sum(offset**2, axis=1) - times**2
    if np.min(denominator) <= 0:
        raise ValueError("Planar initialization touches the inversion light cone")
    tangent_axes = np.linalg.svd(pole[None, :])[2][1:].T
    return (2 * radius**2 / denominator[:, None]) * np.column_stack((times, offset @ tangent_axes))


def find_coordinates(relation, initial, root_count):
    # Refine near pairs first; always use the complete order for final checks.
    first, second = np.triu_indices(len(initial), k=1)
    order = relation[first, second]
    slack, _, _ = spacetime_slack(initial, first, second, order)
    active = (slack < 0.7) | (order != 0)
    coordinates = initial.copy()
    margin = 0.045
    for _ in range(8):
        a, b, desired = first[active], second[active], order[active]

        def loss(flat):
            points = flat.reshape(initial.shape).copy()
            points[:root_count, 0] = 0
            gap, differences, lengths = spacetime_slack(points, a, b, desired)
            bad = gap < margin
            weights = 2 * (gap[bad] - margin)
            values = differences[bad]
            signs = desired[bad]
            normals = values[:, 1:] / np.maximum(lengths[bad, None], 1e-12)
            derivatives = np.column_stack((
                np.where(signs != 0, signs, -np.sign(values[:, 0])),
                np.where((signs != 0)[:, None], -normals, normals),
            ))
            gradient = np.zeros_like(points)
            for dimension, partial in enumerate((weights[:, None] * derivatives).T):
                gradient[:, dimension] = (np.bincount(b[bad], weights=partial, minlength=len(points))
                                          - np.bincount(a[bad], weights=partial, minlength=len(points)))
            gradient[:root_count, 0] = 0
            return np.sum((margin - gap[bad])**2), gradient.ravel()

        result = minimize(loss, coordinates.ravel(), jac=True, method="L-BFGS-B",
                          options={"maxiter": 1600, "ftol": 1e-15, "gtol": 1e-9})
        coordinates = result.x.reshape(initial.shape)
        slack, _, _ = spacetime_slack(coordinates, first, second, order)
        if slack.min() > 0.002:
            return np.rint(coordinates * 100000).astype(np.int64)
        enlarged = active | (slack < margin)
        if np.array_equal(active, enlarged):
            break
        active = enlarged
    raise ValueError(f"No strictly separated certificate found, minimum slack {slack.min():.6f}")


def verify(arm, events, coordinates):
    if set(events) != set(arm["events"]) or len(events) != len(arm["events"]):
        raise ValueError("Event carriers differ")
    relation = order_matrix(arm, events)
    # Keep arithmetic exact, including on an external certificate.
    if (coordinates.ndim != 2 or coordinates.shape[0] != len(events) or coordinates.shape[1] not in (3, 4)
            or not np.issubdtype(coordinates.dtype, np.integer)):
        raise ValueError("One integer spacetime point required per event")
    if np.any(coordinates < -100000000) or np.any(coordinates > 100000000):
        raise ValueError("Coordinate outside safe squared-interval arithmetic bounds")
    coordinates = coordinates.astype(np.int64, copy=False)
    first, second = np.triu_indices(len(events), k=1)
    delta = coordinates[second] - coordinates[first]
    interval = delta[:, 0]**2 - np.sum(delta[:, 1:]**2, axis=1)
    implied = np.where(interval >= 0, np.sign(delta[:, 0]), 0)
    if (np.any(interval == 0) or not np.array_equal(implied, relation[first, second])
            or len(np.unique(coordinates, axis=0)) != len(events)):
        raise ValueError("Coordinates fail strict, two-way order embedding")
    return {"events": len(events), "unordered_pairs_checked": len(first),
            "timelike_comparable_pairs": int(np.sum(interval > 0)),
            "spacelike_incomparable_pairs": int(np.sum(interval < 0)), "null_pairs": 0,
            "minimum_absolute_squared_interval": int(np.abs(interval).min())}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("graphs", type=Path)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--fit", type=Path, help="Write a new certificate")
    group.add_argument("--verify", type=Path, help="Check a saved certificate without fitting")
    parser.add_argument("--planar-from", type=Path, help="Initialize a flat 2+1 fit from a verified flat 3+1 certificate")
    args = parser.parse_args()
    arms, digest = read_orders(args.graphs)
    if args.fit:
        events = sorted(arms["source_2_0"]["events"],
                        key=lambda e: (e[0] == "s", *map(int, e.split("/")[1:])))
        base = json.loads(args.planar_from.read_text()) if args.planar_from else None
        if base is not None and (base["source_graph_sha256"] != digest or base["events"] != events
                                 or base["coordinate_order"] != ["t", "x", "y", "z"]):
            raise ValueError("Incompatible spatial-shell initialization")
        certificate = {"source_graph_sha256": digest,
                       "coordinate_order": ["t", "x", "y"] if base else ["t", "x", "y", "z"],
                       "events": events, "arms": {},
                       "scope": "Existence witnesses on the primary events in flat Minkowski spacetime. Preparations have equal assigned times. Spatial positions and seam times are fitted separately for each observed order, starting from the owner adjacency. Coordinates and unit speed are supplied by the reconstruction. Count density, manifoldlikeness, reconstructed observer clocks and physical propagation require additional evidence."}
        for label, arm in arms.items():
            relation = order_matrix(arm, events)
            if base:
                points = np.asarray(base["arms"][label]["coordinates"])
                verify(arm, events, points)
                root_count = sum(e.startswith("p/") for e in events)
                initial = planar_start(points.astype(float) / 100000, root_count)
            else:
                initial, root_count = initial_positions(events, relation)
            points = find_coordinates(relation, initial, root_count)
            certificate["arms"][label] = {"coordinates": points.tolist(),
                                          "audit": verify(arm, events, points)}
        args.fit.write_text(json.dumps(certificate, separators=(",", ":")) + "\n")
    else:
        if args.planar_from:
            parser.error("--planar-from applies only with --fit")
        certificate = json.loads(args.verify.read_text())
        if certificate["source_graph_sha256"] != digest or set(certificate["arms"]) != set(arms):
            raise ValueError("Certificate names different input graph or arms")
        for label, arm in arms.items():
            item = certificate["arms"][label]
            points = np.asarray(item["coordinates"])
            if certificate["coordinate_order"] != ["t", "x", "y", "z"][:points.shape[1]]:
                raise ValueError("Coordinate columns disagree with the declared spacetime")
            audit = verify(arm, certificate["events"], points)
            if item["audit"] != audit:
                raise ValueError("Saved audit differs from independent all-pair check")
            print(label, audit)


if __name__ == "__main__":
    main()
