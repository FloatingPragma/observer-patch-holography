"""Check native chart centres, ordinary chart seams and the twelve exceptional loops."""

import argparse
from collections import Counter
from functools import cache
import json
from pathlib import Path

import networkx as nx
import numpy as np

from .sphere_scale import read_inputs
from .settled import check, digest


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent / "coupled" / "pilot-geometry.json"
TRANSFORMS = (((2, 1, 1), (0, 1, 0), (0, 0, 1)),
              ((0, 0, 1), (2, 1, 1), (0, 1, 0)),
              ((0, 1, 0), (0, 0, 1), (2, 1, 1)),
              ((1, 0, 1), (1, 1, 0), (0, 1, 1)))
RADIUS = 96


def recurrence(root):
    @cache
    def peer(level, key, slot):
        if level == 0:
            return root[key]["neighbors"][slot], root[key]["reciprocal_slots"][slot]
        parent, child = divmod(key, 4)
        if child == 3:
            return 4*parent+(slot+1)%3, 1
        if slot == 1:
            return 4*parent+3, (child+2)%3
        other, back = peer(level-1, parent, child if slot == 0 else (child-1)%3)
        return (4*other+(back+1)%3, 2) if slot == 0 else (4*other+back, 0)
    return peer


def pentagons(graph):
    rings = set()

    def walk(path):
        if len(path) == 5:
            if path[0] in graph[path[-1]]:
                rings.add(tuple(path) if path[1] < path[-1] else tuple([path[0], *path[:0:-1]]))
            return
        for nxt in graph[path[-1]]:
            if nxt > path[0] and nxt not in path:
                walk([*path, nxt])

    for node in sorted(graph):
        walk([node])
    return sorted(rings)


def fine_centroid(key, depth):
    """Integer barycentric numerator of a leaf centroid in its ancestor triangle."""
    b = (1, 1, 1)
    for _ in range(depth):
        key, digit = divmod(key, 4)
        b = tuple(sum(x*y for x, y in zip(row, b, strict=True)) for row in TRANSFORMS[digit])
    check(sum(b) == 3*2**depth, "Coordinate chart does not preserve affine weights")
    return key, b


def rings_from_root(root, level, peer):
    cycles = pentagons({i: row["neighbors"] for i, row in enumerate(root)})
    check(len(cycles) == 12 and Counter(v for ring in cycles for v in ring)
          == {v: 3 for v in range(20)}, "Expected three different root corners per triangle")
    fine = []
    for ring in cycles:
        next_ring = []
        for i, key in enumerate(ring):
            first = root[key]["neighbors"].index(ring[i-1])
            second = root[key]["neighbors"].index(ring[(i+1)%5])
            corner, = [j for j in range(3) if {first, second} == {j, (j-1)%3}]
            next_ring.append((4*key+corner)*4**(level-1))
        for a, b in zip(next_ring, next_ring[1:]+next_ring[:1], strict=True):
            check(b in [peer(level, a, slot)[0] for slot in range(3)], "Refined corner loop fails to close")
        fine.append(next_ring)
    return fine


def ball(adjacent, centre, radius):
    layers = [{centre}]
    edges = {}
    seen = {centre}
    for r in range(radius+1):
        next_layer = set()
        for owner in layers[-1]:
            peers = adjacent(owner)
            edges[owner] = peers
            next_layer.update(peers)
        if r < radius:
            layers.append(next_layer-seen)
            seen.update(layers[-1])
    return layers, {owner: tuple(q for q in peers if q in seen) for owner, peers in edges.items()}


def honeycomb_adjacent(point):
    x, y, colour = point
    sign = 2*colour-1
    return ((x, y, 1-colour), (x+sign, y, 1-colour), (x, y+sign, 1-colour))


def small_graph(layers, edges):
    visible = {node: r for r, nodes in enumerate(layers[:9]) for node in nodes}
    out = nx.Graph()
    out.add_nodes_from((v, {"radius": r}) for v, r in visible.items())
    out.add_edges_from((v, w) for v in visible for w in edges[v] if w in visible)
    return out


def summarize(adjacent, label, origin, level):
    layers, graph = ball(adjacent, origin, RADIUS)
    shell_sizes = [len(s) for s in layers]
    root_faces = sorted({label(v)//4**level for v in graph})
    first_cross = next((r for r, layer in enumerate(layers)
                        if any(label(v)//4**level != label(origin)//4**level for v in layer)), None)
    same_flat = nx.is_isomorphic(small_graph(layers, graph), FLAT,
                                 node_match=lambda a, b: a["radius"] == b["radius"])
    all_flat_counts = all(n == 3*r if r else n == 1 for r, n in enumerate(shell_sizes))
    near = set().union(*layers[:9])
    loops = pentagons({v: [q for q in graph[v] if q in near] for v in near})
    return {"native_origin": str(label(origin)), "checked_wired_radius": RADIUS,
            "different_root_faces_touching_ball": root_faces, "first_hop_on_a_different_root_face": first_cross,
            "exact_rooted_honeycomb_isomorphism_at_radius_8": same_flat,
            "all_shell_sizes_equal_intact_honeycomb_through_radius_96": all_flat_counts,
            "closed_native_ball_origins_at_96": len(graph),
            "pentagonal_cycles_within_radius_8": [[str(label(v)) for v in ring] for ring in loops]}


FLAT = small_graph(*ball(honeycomb_adjacent, (0, 0, 0), 8))


def calculate(archive):
    provenance = json.loads((HERE / "provenance.json").read_text())
    root = json.loads(ROOT.read_text())["native_root"]
    peer = recurrence(root)
    output = {}
    for name in ("level8", "level10", "level13", "level202-r7904"):
        manifest, geometry, raw, pins = read_inputs(archive, name, provenance)
        level = geometry["level"]
        base = int(geometry.get("address_base", 0))
        keys = None
        if not manifest["closure_certified"]:
            path = archive / name / "material" / "keys.u64"
            pin = manifest["files"][f"{name}/material/keys.u64"]
            check(path.stat().st_size == pin["bytes"] == 8*manifest["owners"], "Incorrect key archive length")
            pins["keys.u64"] = pin["sha256"]
            keys = np.memmap(path, mode="r", dtype="<u8", shape=(manifest["owners"],))
        wires, reverse, core = (raw.get(k) for k in ("neighbors.u32", "reverse.u8", "core-mask.u8"))

        def label(i):
            return base+int(keys[i]) if keys is not None else i

        @cache
        def adjacent(i):
            result = tuple(map(int, wires[i]))
            check(core is None or core[i, 0] == 1, "Topology control left reporting core")
            for slot, neighbour in enumerate(result):
                check(neighbour < manifest["owners"], "Truncated topology control")
                back = int(reverse[i, slot])
                check((label(neighbour), back) == peer(level, label(i), slot)
                      and int(wires[neighbour, back]) == i and int(reverse[neighbour, back]) == slot,
                      "Archive edge does not match the independent native address rule")
            return result

        result = {"manifest_sha256": provenance["runs"][name]["manifest_sha256"],
                  "wire_inputs_manifest_sha256": pins}
        if manifest["closure_certified"]:
            loops = rings_from_root(root, level, peer)
            for loop in loops:
                check(all(b in adjacent(a) for a, b in zip(loop, loop[1:]+loop[:1], strict=True)),
                      "Root vertex cycle not witnessed by the archived neighbours")
            result["twelve_fine_pentagon_rings"] = loops
            result["root_corner"] = summarize(adjacent, label, 0, level)
            result["regular_root_edge_midpoint"] = summarize(adjacent, label, 4**(level-2), level)
            result["face_interior"] = summarize(adjacent, label, 4**level-1, level)
            check(not result["root_corner"]["exact_rooted_honeycomb_isomorphism_at_radius_8"]
                  and bool(result["root_corner"]["pentagonal_cycles_within_radius_8"])
                  and result["regular_root_edge_midpoint"]["exact_rooted_honeycomb_isomorphism_at_radius_8"]
                  and result["regular_root_edge_midpoint"]["first_hop_on_a_different_root_face"] == 1
                  and result["face_interior"]["exact_rooted_honeycomb_isomorphism_at_radius_8"]
                  and result["face_interior"]["first_hop_on_a_different_root_face"] is None,
                  "Failed to separate a pure chart crossing, corner or face interior")
        else:
            centre = geometry["center_index"]
            exact = label(centre)
            check(exact == int(geometry["center"]) and base % 4**16 == 0, "Incorrect centre or chart alignment")
            root_face, root_chart = fine_centroid(exact, level)
            _, relative_chart = fine_centroid(exact-base, 16)
            result["central_topology"] = summarize(adjacent, label, centre, level)
            result["centre_root_face"] = root_face
            result["minimum_hops_to_leave_16_child_chart_lower_bound"] = (min(relative_chart)+2)//2
            result["minimum_hops_to_leave_root_face_lower_bound"] = str((min(root_chart)+2)//2)
            result["centroid_numerator_on_16_child_chart"] = list(relative_chart)
            result["centroid_numerator_on_root_face"] = list(map(str, root_chart))
            result["all_buffered_owners_stay_in_16_child_chart_by_bound"] = (
                geometry["source_radius"] < result["minimum_hops_to_leave_16_child_chart_lower_bound"])
            check(result["all_buffered_owners_stay_in_16_child_chart_by_bound"]
                  and result["central_topology"]["all_shell_sizes_equal_intact_honeycomb_through_radius_96"],
                  "Large Level 202 aperture does not have the declared combinatorial chart control")
        output[name] = result
    return {"release": provenance["release"], "root_table_sha256": digest(ROOT),
            "scope": "Exact native wired topology and an unfolded barycentric refinement chart, without enrolment, "
                     "proper length, curvature inferred from a physical meter, or a clustered material distribution.",
            "closed_refinement": {"owner_triangles": "20*4^L", "wire_crossings_between_root_faces": "30*2^L",
                                  "degree_five_primal_vertices_dual_pentagons": 12},
            "runs": output}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--output", type=Path, default=HERE / "native-geometry-locality.json")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    payload = json.dumps(calculate(args.archive), indent=2, allow_nan=False)+"\n"
    if args.verify:
        check(args.output.read_text() == payload, "Geometry locality replay differs")
    else:
        args.output.write_text(payload)
