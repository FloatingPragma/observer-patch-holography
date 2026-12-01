"""Incidence-only gateway charts and the native two-lane refinement discriminator."""
import argparse
from collections import Counter, deque
import json
from pathlib import Path
import sys


def mul(a, b):
    return tuple(a[p] for p in b)


def inv(a):
    return tuple(a.index(j) for j in range(len(a)))


def cell_orientation(triangles):
    """Orient adjacent faces oppositely on their shared seam."""
    undirected = set(triangles)
    first = min(undirected)
    pending = deque([first])
    direction = {}
    while pending:
        a, b, c = face = pending.popleft()
        if tuple(sorted(face)) not in undirected:
            continue
        undirected.remove(tuple(sorted(face)))
        for u, v in ((a, b), (b, c), (c, a)):
            assert (u, v) not in direction
            direction[u, v] = tuple(face)
            neighbour = next((t for t in undirected if {u, v}.issubset(t)), None)
            if neighbour is not None:
                w = next(p for p in neighbour if p not in (u, v))
                pending.append((v, u, w))
    assert len(direction) == 60
    return direction


def proper_actions(carrier):
    faces = cell_orientation(carrier.cell().faces())
    oriented = set(faces.values())
    all_maps = carrier.automorphisms(carrier.CELL_SEAMS)
    proper = tuple(g for g in all_maps if all(tuple(g[i] for i in face) in
                   {(a, b, c) for x, y, z in oriented for (a, b, c) in ((x, y, z), (y, z, x), (z, x, y))}
                   for face in oriented))
    assert len(proper) == 60
    return proper


class AmbiguousFrame(ValueError):
    """Multiple rotations minimize the same pointed mouth chart."""


def choose_frame(group, mouths, pointer):
    by_key = {}
    for g in group:
        if g[pointer] != 0:
            continue
        key = tuple(sorted(g[p] for p in mouths))
        by_key.setdefault(key, []).append(g)
    lowest = min(by_key)
    if len(by_key[lowest]) != 1:
        raise AmbiguousFrame("The pointed mouth chart has a nontrivial stabilizer")
    return by_key[lowest][0]


def tables(board, proper):
    mouths_by_cell = [[] for _ in range(board.cells)]
    route = {c: {} for c in range(board.cells)}
    for a, b in board.external:
        u, pa = divmod(a, 12)
        v, pb = divmod(b, 12)
        route[u][v] = pa, pb
        route[v][u] = pb, pa
        mouths_by_cell[u].append(pa)
        mouths_by_cell[v].append(pb)
    frame = {(u, p): choose_frame(proper, packet, p)
             for u, packet in enumerate(mouths_by_cell) for p in packet}
    # Prove independent relabeling equivariance at every pointed packet.
    relabel_checks = 0
    for (u, p), chart in frame.items():
        for change in proper:
            assert choose_frame(proper, [change[x] for x in mouths_by_cell[u]], change[p]) == mul(chart, inv(change))
            relabel_checks += 1
    action = {(u, v): mul(inv(frame[v, pb]), frame[u, pa])
              for u, ports in route.items() for v, (pa, pb) in ports.items()}
    assert all(inv(a) == action[v, u] for (u, v), a in action.items())
    assert all(action[u, v][pa] == pb for u, ports in route.items() for v, (pa, pb) in ports.items())
    return route, action, relabel_checks


def tree_words(route, action, root, identity, allowed=None):
    frames = {root: identity}
    paths = {root: (root,)}
    pending = deque([root])
    while pending:
        u = pending.popleft()
        for v in sorted(route[u]):
            if v in frames or (allowed is not None and v not in allowed):
                continue
            frames[v] = mul(action[u, v], frames[u])
            paths[v] = paths[u] + (v,)
            pending.append(v)
    return frames, paths


def closure(gens, identity):
    found = {identity}
    pending = deque([identity])
    while pending:
        present = pending.popleft()
        for g in gens:
            after = mul(g, present)
            if after not in found:
                found.add(after)
                pending.append(after)
    return found


def cycle_panel(route, action, identity):
    frames, words = tree_words(route, action, 0, identity)
    assert len(frames) == len(route)
    loops = []
    for u, v in action:
        if u >= v or words[v][:-1] == words[u] or words[u][:-1] == words[v]:
            continue
        operator = mul(inv(frames[v]), mul(action[u, v], frames[u]))
        loops.append({"path": [*words[u], *reversed(words[v])], "port_map": operator})
    return len(closure([t["port_map"] for t in loops], identity)), loops


def directly_refine(coarse_route, coarse_action, fine_route, fine_action, identity):
    assert len(fine_route) == len(coarse_route) * 4
    child_frames, child_paths = {}, {}
    for parent in coarse_route:
        members = set(range(4 * parent, 4 * parent + 4))
        root = 4 * parent + 3
        frames, paths = tree_words(fine_route, fine_action, root, identity, allowed=members)
        assert set(frames) == members
        assert sum(v in members for u in members for v in fine_route[u]) == 6
        child_frames.update(frames)
        child_paths.update(paths)
    fine_lanes = {}
    for u, v in fine_action:
        parents = u // 4, v // 4
        if parents[0] != parents[1]:
            assert parents[1] in coarse_route[parents[0]]
            fine_lanes.setdefault(parents, []).append((u, v))
    assert set(fine_lanes) == set(coarse_action)
    assert {len(lanes) for lanes in fine_lanes.values()} == {2}
    decoded = {}
    inherited = {}
    for (a, b), lanes in fine_lanes.items():
        for u, v in lanes:
            decoded[a, b, u, v] = mul(inv(child_frames[v]), mul(fine_action[u, v], child_frames[u]))
            inherited[u, v] = mul(child_frames[v], mul(coarse_action[a, b], inv(child_frames[u])))
            assert mul(inv(child_frames[v]), mul(inherited[u, v], child_frames[u])) == coarse_action[a, b]
    repaired = dict(fine_action)
    repaired.update(inherited)
    paired = []
    for (a,b), lanes in sorted(fine_lanes.items()):
        if a > b:
            continue
        (u, v), (w, z) = sorted(lanes)
        first, second = decoded[a, b, u, v], decoded[a, b, w, z]
        natural_difference = mul(inv(second), first)
        paired.append({"coarse_pair": [a,b], "fine_lanes": [[u,v], [w,z]],
                       "child_root_to_lane_paths": [child_paths[x] for x in (u,v,w,z)],
                       "directly_reselected_first_lane": first, "directly_reselected_second_lane": second,
                       "lane_difference": natural_difference,
                       "changed_port_labels": sum(a != b for a,b in enumerate(natural_difference))})
    return repaired, paired


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rer", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    sys.path.insert(0, str(args.rer.resolve()))
    from model.executable_model import carrier
    proper = proper_actions(carrier)
    identity = tuple(range(12))
    zero, one, two = map(carrier.federation, (0,1,2))
    route0, action0, audit0 = tables(zero, proper)
    route1, action1, audit1 = tables(one, proper)
    route2, action2, audit2 = tables(two, proper)
    raw0, witnesses0 = cycle_panel(route0, action0, identity)
    raw1, witnesses1 = cycle_panel(route1, action1, identity)
    raw2, witnesses2 = cycle_panel(route2, action2, identity)
    inherited1, paired1 = directly_refine(route0, action0, route1, action1, identity)
    inherited2, paired2 = directly_refine(route1, inherited1, route2, action2, identity)
    propagated1, __ = cycle_panel(route1, inherited1, identity)
    propagated2, __ = cycle_panel(route2, inherited2, identity)
    result = {
        "proper_port_maps_from_facial_incidence": len(proper),
        "pointed_packet_relabelings_checked": [audit0,audit1,audit2],
        "map_group_sizes_for_direct_reselection": [raw0,raw1,raw2],
        "map_group_sizes_when_inheriting_coarse_map": [raw0,propagated1,propagated2],
        "direct_lane_mismatch_counts": [sum(bool(i["changed_port_labels"]) for i in paired)
                                             for paired in (paired1, paired2)],
        "direct_lane_disagreement_changed_ports_histograms": [
            dict(Counter(i["changed_port_labels"] for i in paired)) for paired in (paired1, paired2)],
        "number_coarse_gateways_inherited_equal_through_both_lanes": [len(paired1),len(paired2)],
        "native_level0_closed_path_generators": witnesses0,
        "native_level1_closed_path_generators": witnesses1,
        "native_level2_closed_path_generators": witnesses2,
        "level1_lane_diagnostics": paired1,
        "level2_lane_diagnostics": paired2,
        "scope": (
            "These are public chart relabelings from pointed mouth incidences. "
            "The refined repair carries each parent edge chart action through the two child trees. "
            "No demonstrated physical stock operation supplies the code implementer."
        ),
    }
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({k: v for k,v in result.items() if not k.endswith(("generators","diagnostics"))},indent=2))


if __name__ == "__main__":
    main()
