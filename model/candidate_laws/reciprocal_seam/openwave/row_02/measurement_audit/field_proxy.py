"""Read exact balanced-field proxies on two observed Level 202 charts."""

import argparse
from collections import deque
from hashlib import sha256
import json
from pathlib import Path

import sympy as sy

NATIVE_CHARGED_AT_VACANT = 1569296118
SECOND_CHARGED_AT_VACANT = 1597173462


def cut_ball(graph, root, radius):
    distance = {root: 0}
    todo = deque([root])
    while todo:
        left = todo.popleft()
        if distance[left] == radius:
            continue
        for right in graph[left]:
            if right not in distance:
                distance[right] = distance[left] + 1
                todo.append(right)
    return distance


def graph_for(root, camera):
    raw = (root / (camera + ".json")).read_bytes()
    manifest = json.loads((root / "manifest.json").read_text())
    expected = {
        "row9": "c0860409023144b2658b6594d4cee3328e08152ef3b2e1e2a25bf0213066e9be",
        "face": "b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4",
    }
    assert (
        sha256(raw).hexdigest()
        == manifest["cameras"][camera]["sha256"]
        == expected[camera]
    )
    rows = {row[0]: row for row in json.loads(raw)["nodes"]}
    graph = {x: [] for x in rows}
    for x, row in rows.items():
        for k, y in enumerate(row[4]):
            if y is None or row[6][k] >> 4 == 3:
                continue
            back = row[5][k]
            assert rows[y][4][back] == x and rows[y][5][back] == k
            assert rows[y][8][back] == -row[8][k]
            graph[x].append(y)
    return rows, graph


def retained_birth(rows, site):
    row = rows[site]
    partner = next(row[4][s] for s, v in enumerate(row[6]) if v >> 4 == 1)
    assert row[8][5:7] == [0, -3], row
    return partner


def edges_for(graph, selected):
    return [
        (a, b) for a in sorted(selected) for b in graph[a] if b in selected and b > a
    ]


def cycle_for(adjacency, source):
    paths = {}
    touched = {source}
    queue = deque()
    for neighbor in adjacency[source]:
        paths[neighbor] = [source, neighbor]
        queue.append(neighbor)
        touched.add(neighbor)
    while queue:
        left = queue.popleft()
        for right in adjacency[left]:
            if right == source:
                continue
            if right not in touched:
                touched.add(right)
                paths[right] = paths[left] + [right]
                queue.append(right)
            elif paths[right][1] != paths[left][1]:
                return paths[left] + paths[right][:0:-1]
    raise RuntimeError("No sourced cycle")


def flow_system(graph, distance):
    nodes = sorted(distance)
    edges = edges_for(graph, distance)
    matrix = sy.zeros(len(nodes) - 1, len(edges))
    idx = {node: i for i, node in enumerate(nodes)}

    def put(vertex, column, value):
        position = idx[vertex]
        if position:
            matrix[position - 1, column] = value

    for j, (left, right) in enumerate(edges):
        put(left, j, 1)
        put(right, j, -1)
    longitudinal = matrix.T * (matrix * matrix.T).inv(method="DM")
    subgraph = {
        node: [peer for peer in graph[node] if peer in distance] for node in nodes
    }
    return nodes, edges, matrix, longitudinal, subgraph


def rhs(nodes, negative, positive):
    q = dict.fromkeys(nodes, 0)
    q[negative] = -3
    for vertex in positive:
        q[vertex] += 1
    assert sum(q.values()) == 0
    return sy.Matrix([q[v] for v in nodes[1:]])


def get_cycle(edges, cycle):
    oriented = [(left, right) for left, right in zip(cycle, cycle[1:] + cycle[:1])]
    return sy.Matrix(
        [1 if (u, v) in oriented else -1 if (v, u) in oriented else 0 for u, v in edges]
    )


def measure(root, camera, source):
    rows, graph = graph_for(root, camera)
    partner = retained_birth(rows, source)
    ball = cut_ball(graph, source, 9)
    nodes, edges, matrix, minimal, adjacency = flow_system(graph, ball)
    cycle = cycle_for(adjacency, source)
    transverse = get_cycle(edges, cycle)
    assert len(cycle) == 6 and matrix * transverse == sy.zeros(len(nodes) - 1, 1)
    by_radius = {r: sorted(k for k, v in ball.items() if v == r) for r in range(1, 6)}
    first = by_radius[1]
    assert len(first) == 3
    placements = {
        "three_compensators_radius_1": first,
        "three_compensators_radius_2": by_radius[2][:3],
        "three_compensators_radius_5": by_radius[5][:3],
    }
    records = {}
    configurations = {}
    for tag, positive in placements.items():
        q = rhs(nodes, source, positive)
        electric = minimal * q
        assert matrix * electric == q
        assert electric.dot(transverse) == 0
        noisy = electric + transverse
        assert matrix * noisy == q
        configurations[tag] = electric
        records[tag] = {
            "compensators": positive,
            "minimum_norm": str(electric.dot(electric)),
            "minimum_norm_decimal": float(electric.dot(electric)),
            "with_same_cut_readings_and_added_circulation": str(noisy.dot(noisy)),
            "energy_difference": str(noisy.dot(noisy) - electric.dot(electric)),
        }
    # Two disjoint charge-support sets on a fixed connected physical chart. Compute the
    # longitudinal field globally in both one-tag arms, prior to asking for the joint readout.
    pairing = []
    for r in (1, 2):
        first_placement = by_radius[r][:3]
        en = minimal * rhs(nodes, source, first_placement)
        charge_support = {source, *first_placement}
        remote = next(
            u for u, d in sorted(ball.items()) if d >= 5 and rows[u][8][5:7] == [0, -3]
        )
        neighbor_distances = cut_ball(adjacency, remote, r)
        near = sorted(
            u
            for u, d in neighbor_distances.items()
            if d == r and u not in charge_support
        )[:3]
        if len(near) != 3:
            continue
        assert {remote, *near}.isdisjoint(charge_support)
        other = minimal * rhs(nodes, remote, near)
        separate = en.dot(en) + other.dot(other)
        together = (en + other).dot(en + other)
        connected = together - separate
        assert connected == 2 * en.dot(other)
        pairing.append(
            {
                "compensator_rings": r,
                "other_charge": remote,
                "other_charge_partner": retained_birth(rows, remote),
                "other_compensators": near,
                "first_separate": str(en.dot(en)),
                "other_separate": str(other.dot(other)),
                "predicted_independent_sum": str(separate),
                "cross_term_exact": str(connected),
                "cross_term_decimal": float(connected),
                "equivalent_keV_if_first_anchored": float(511 * together / en.dot(en)),
                "separate_sum_on_same_anchor": float(511 * separate / en.dot(en)),
            }
        )
    return {
        "camera": camera,
        "source": source,
        "formation_partner": partner,
        "vertices": len(nodes),
        "edges": len(edges),
        "face_cycle": cycle,
        "placements": records,
        "disjoint_two_tag_arms": pairing,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Audit field norm on prepared charge-balanced Level 202 subgraphs."
    )
    parser.add_argument(
        "camera_dir",
        type=Path,
        help="manifest-authenticated LDC docs/LSS/data/player-electric directory",
    )
    args = parser.parse_args()
    print(
        json.dumps(
            [
                measure(args.camera_dir, "row9", NATIVE_CHARGED_AT_VACANT),
                measure(args.camera_dir, "face", SECOND_CHARGED_AT_VACANT),
            ],
            indent=2,
        )
    )
