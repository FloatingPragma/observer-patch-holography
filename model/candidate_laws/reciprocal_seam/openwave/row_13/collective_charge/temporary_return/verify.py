"""Independent exact check using archived darts and first-order face flux."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import lcm
from pathlib import Path

import networkx as nx
import numpy as np

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "result.json"
ARCHIVE = HERE.parents[3] / "runs/level1-seed2026120113.npz"
ENDS = (131, 132, 133, 262, 394)
CONTACTS = ((44, 48), (40, 56))
TIPS = {41, 43, 46, 47, 51, 52}


def wiring():
    """Trace native face orbits, then join the regions of omitted gateways."""
    with np.load(ARCHIVE, allow_pickle=False) as data:
        peer = data["neighbors"].astype(int)
        back = data["reverse"].astype(int)
        journal = data["primary_rows"]
    darts = {(a, k) for a in range(len(peer)) for k in range(3)}
    opposing = {d: (int(peer[d]), int(back[d])) for d in darts}
    enrolled = {d for d in darts if (int(journal[d[0], 7]) >> d[1]) & 1}
    enrolled = {d for d in enrolled if opposing[d] in enrolled}
    graph = nx.Graph((d[0], opposing[d][0]) for d in enrolled)
    owners = nx.node_connected_component(graph, 0)
    seam_darts = {d for d in enrolled if d[0] in owners}
    face = {}
    while darts - face.keys():
        start = min(darts - face.keys())
        d = start
        while d not in face:
            face[d] = start
            a, k = opposing[d]
            d = a, (k+1) % 3
        assert d == start
    dual = nx.Graph()
    dual.add_nodes_from(set(face.values()))
    dual.add_edges_from((face[d], face[opposing[d]]) for d in darts - seam_darts)
    groups = sorted(map(sorted, nx.connected_components(dual)))
    merged = {f: i for i, group in enumerate(groups) for f in group}
    corners = [0] * len(groups)
    for f in face.values():
        corners[merged[f]] += 1
    sides = {}
    for d in seam_darts:
        other = opposing[d]
        if d[0] < other[0]:
            sides[d[0], other[0]] = merged[face[d]], merged[face[other]]
    rows = [[] for _ in corners]
    for e, (left, right) in sorted(sides.items()):
        if left != right:
            rows[left].append((e, 1))
            rows[right].append((e, -1))
    for row in rows:
        boundary = dict.fromkeys(owners, 0)
        for (x, y), sign in row:
            boundary[x] += sign
            boundary[y] -= sign
        assert not any(boundary.values())
    assert len(owners) == 80 and len(sides) == 105 and len(rows) == 27
    assert sum(corners) == 240
    faces = nx.Graph(sides.values())
    assert nx.is_connected(faces)  # C has exactly one face null direction.
    return corners, sides, rows


def response(source, corners, sides, rows, last, *, reverse=False, extra_nine=False,
             trajectory=False, initial_flux_pair=None, initial_current=1):
    """Use p=3 Phi, where Phi is the signed magnetic flux through a face."""
    factor = lcm(*(3 * c for c in corners)) * (9 if extra_nine else 1)
    weights = [2 * factor // (3*c*(9 if extra_nine else 1)) for c in corners]
    electric = dict.fromkeys(sides, 0)
    electric[tuple(sorted(source))] = initial_current
    p = [0] * len(corners)
    if initial_flux_pair is not None:
        a, b = initial_flux_pair
        p[a], p[b] = 1, -1
    cumulative = dict.fromkeys(sides, 0)
    result = [cumulative.copy()]
    history = [(electric.copy(), p.copy())]
    for k in range(last):
        cumulative = {edge: factor*v + electric[edge] for edge, v in cumulative.items()}
        result.append({edge: -v * factor**(last-k-1) for edge, v in cumulative.items()})
        if reverse:
            electric = {edge: factor*v + weights[l]*p[l] - weights[r]*p[r]
                        for edge, v in electric.items() for l, r in [sides[edge]]}
            # Drift first. The flux kick reads the electric field after drift.
            p = [factor*v - sum(sign*electric[edge] for edge, sign in row)
                 for row, v in zip(rows, p, strict=True)]
        else:
            unscaled_p = [v - sum(sign*electric[edge] for edge, sign in row)
                          for row, v in zip(rows, p, strict=True)]
            electric = {edge: factor*v + weights[l]*unscaled_p[l] - weights[r]*unscaled_p[r]
                        for edge, v in electric.items() for l, r in [sides[edge]]}
            p = [factor*v for v in unscaled_p]
        assert sum(p) == 0
        if trajectory:
            history.append((electric.copy(), p.copy()))
    return history if trajectory else result, factor


def reconstruct():
    corners, sides, rows = wiring()
    region = TIPS.union(*CONTACTS)
    moves = sorted((x, y) for edge in sides for x, y in (edge, edge[::-1])
                   if x in TIPS and y not in region)
    fields = [response(contact, corners, sides, rows, max(ENDS))[0] for contact in CONTACTS]
    factor = lcm(*(3*c for c in corners))
    den = 18 * factor**(max(ENDS)-1)
    digest = sha256()
    zeros = {str(n): [] for n in ENDS}
    minima = {"133": None, "joint": None}
    ties = {key: [] for key in minima}
    windows = list(combinations(range(132), 2))
    wrap = 0

    def compare(key, gap, case, pairs):
        if minima[key] is None or gap < minima[key]:
            minima[key] = gap
            ties[key].clear()
        if gap == minima[key]:
            ties[key].append({"case": case, "shifts_A_B": [
                [str(Fraction(v, den)) for v in pair] for pair in pairs]})

    for move in moves:
        edge = tuple(sorted(move))
        orientation = -1 if move == edge else 1
        for s, r in windows:
            case = [*move, s, r]
            points = [[orientation * (v[n-s][edge] - v[n-r][edge]) for v in fields]
                      for n in ENDS]
            gaps = [sum(map(abs, point)) for point in points]
            wrap = max(wrap, *gaps)
            for n, gap in zip(ENDS, gaps, strict=True):
                if gap == 0:
                    zeros[str(n)].append(case)
            compare("133", gaps[2], case, [points[2]])
            compare("joint", max(gaps[i] for i in (0, 3, 4)), case,
                    [points[i] for i in (0, 3, 4)])
            heading = ",".join(str(k) for k in case)
            tail = ",".join(format(v, "x") for point in points for v in point)
            digest.update(f"{heading}:{tail}\n".encode("ascii"))
    return {"count": len(windows)*len(moves), "zero_cases": zeros,
            "extrema": {key: {"min": str(Fraction(v, den)), "ties": ties[key]}
                        for key, v in minima.items()},
            "wrap_max": str(Fraction(wrap, den)), "ordered_sha256": digest.hexdigest(),
            "denominator": str(den)}


def verify(receipt, independent):
    contract = receipt["contract"]
    if (contract["law"], contract["step"], contract["clock"], contract["h"], contract["kappa"]) != (
        "Reciprocal Seam v3", ["magnetic flux", "electric"], "paired c3/c6", "1/3", 18
    ):
        raise ValueError("Wrong v3 contract")
    stored = receipt["census"]
    for key, expected in independent.items():
        found = stored[key]
        if key == "extrema":
            found = {name: found[name] for name in expected}
        if found != expected:
            raise ValueError(f"Independent census differs at {key}")


if __name__ == "__main__":
    verify(json.loads(RECEIPT.read_bytes()), reconstruct())
    print("Independent first-order census agrees through 394")
