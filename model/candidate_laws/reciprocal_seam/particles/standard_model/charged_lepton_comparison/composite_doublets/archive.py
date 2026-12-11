"""Find connected candidates in the fixed 32-owner aperture and calculate their joint readouts."""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path
from struct import pack

import networkx as nx
import numpy as np

from ..... import electric

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
REQUIRED = sorted([0, -3, -3, 1, 1, 1])


def sharp_label(seed, key):
    """A commissioned basis reader records the label that the published sampler maps to charge."""
    trial = 0
    while True:
        data = b"reciprocal-seam-electric-stock\0" + pack("<4Q", seed, 0, key, trial)
        byte = sha256(data).digest()[0]
        if byte < 255:
            return 1 + byte % 5
        trial += 1


def survey(run, sites):
    manifest = (run / "manifest.json").read_bytes()
    assert sha256(manifest).hexdigest() == MANIFEST
    seed = json.loads(manifest)["seed"]
    folder = run / "material"
    keys = np.memmap(folder / "keys.u64", "<u8", "r")
    indices = np.searchsorted(keys, sites)
    assert list(keys[indices]) == sites
    positions = {int(row): i for i, row in enumerate(indices)}

    def read(file, dtype, width):
        return np.memmap(folder / file, dtype, "r").reshape(-1, width)[indices]

    rows = read("rows.u8", "u1", 48)
    flux = read("electric.i8", "i1", 8)
    neighbours = read("neighbors.u32", "<u4", 3)
    reverse = read("reverse.u8", "u1", 3)
    assert all(read("core-mask.u8", "u1", 1)[:, 0] == 1)
    graph = nx.Graph()
    graph.add_nodes_from(sites)
    pins, records = {}, {}
    for i, site in enumerate(sites):
        pins[site] = []
        for slot, peer_row in enumerate(neighbours[i]):
            if int(peer_row) not in positions:
                continue
            j, back = positions[int(peer_row)], int(reverse[i, slot])
            assert neighbours[j, back] == indices[i] and reverse[j, back] == slot
            enrolled = bool(int(rows[i, 7]) & (1 << slot) and int(rows[j, 7]) & (1 << back))
            assert enrolled == (flux[i, slot] != -128) == (flux[j, back] != -128)
            if enrolled:
                assert int(flux[i, slot]) == -int(flux[j, back])
                graph.add_edge(site, sites[j])
                pins[site].append(sites[j])
        initial_load, load, payload = map(int, rows[i, :3])
        initial_q, q = map(int, flux[i, 5:7])
        code = sharp_label(seed, site) if initial_load == 1 else electric.SHARP_STOCKS[initial_load]
        assert electric.CHARGE_THIRDS[code] == initial_q
        if payload == 2:
            code = {0: 4, -3: 5}[q]
        assert electric.CHARGE_THIRDS[code] == q
        records[site] = (load, q, payload, code)
    return graph, pins, records


def catalogue(graph, records):
    shapes = {frozenset([x]) for x in graph}
    for _ in range(5):
        shapes = {s | {v} for s in shapes for u in s for v in graph[u] if v not in s}
    hits = {s for s in shapes if all(records[x][0] == 1 for x in s)
            and sorted(records[x][1] for x in s) == REQUIRED}
    # Reverse the enumeration order: start with the three charge counts, then ask for connectedness.
    pools = {q: [x for x,(n,t,_,_) in records.items() if (n,t) == (1,q)] for q in (0,-3,1)}
    independent = set()
    for neutral, negative, positive in product(pools[0], combinations(pools[-3],2), combinations(pools[1],3)):
        s = frozenset([neutral, *negative, *positive])
        if nx.is_connected(graph.subgraph(s)):
            independent.add(s)
    assert independent == hits
    return len(shapes), sorted(tuple(sorted(s)) for s in hits)


def comparison(graph, support, weak, colours, records, references):
    # Balance a fresh copy by routing each owner's measured charge to a common root.
    # A common tree preserves equality of complete link words under either ordering of comparisons.
    tree = nx.bfs_tree(graph, min(graph), sort_neighbors=sorted).to_undirected()
    graph_edges = sorted(tuple(sorted(e)) for e in graph.edges)
    base = {x: records[x][3] if x in support else 0 for x in graph}
    for code, x in enumerate(references, 1):
        assert base[x] == 0
        base[x] = code
    assert sum(electric.CHARGE_THIRDS[v] for v in base.values()) == 0

    def oriented(a, b):
        return (a,b,1) if a < b else (b,a,-1)

    field = dict.fromkeys(graph_edges, 0)
    for x, stock in base.items():
        path = nx.shortest_path(tree, x, min(graph))
        for a,b in zip(path,path[1:]):
            i,j,sign = oriented(a,b)
            field[i,j] += sign*electric.CHARGE_THIRDS[stock]
    for x in graph:
        assert sum((1 if a == x else -1)*v for (a,b),v in field.items() if x in (a,b)) == electric.CHARGE_THIRDS[base[x]]

    def full_swap(stocks, links, a, b):
        i,j,sign = oriented(a,b)
        term = electric.swap_term(stocks[a], stocks[b], sign*links[i,j])
        assert term.amplitude == 1 and term.collar is None
        stocks[a], stocks[b] = term.left, term.right
        links[i,j] = sign*term.flux

    def permute(stocks, links, holders, order):
        original = [stocks[x] for x in holders]
        current = list(range(3))
        for i, dest in enumerate(order):
            j = current.index(dest)
            if i == j:
                continue
            path = nx.shortest_path(tree, holders[i], holders[j])
            hops = list(zip(path,path[1:]))
            for a,b in hops + list(reversed(hops[:-1])):
                full_swap(stocks,links,a,b)
            current[i],current[j] = current[j],current[i]
        assert [stocks[x] for x in holders] == [original[i] for i in order]

    b = list(range(3))
    cycles = [b, b[1:]+b[:1], b[2:]+b[:2]]
    total_colour = total_symmetric = total_joint_symmetric = 0
    for order in permutations(b):
        copies, links = base.copy(), field.copy()
        permute(copies, links, colours, order)
        parity = (-1)**sum(a>b for a,b in combinations(order,2))
        total_colour += parity * (copies == base and links == field)
        for i, cycle in enumerate(cycles):
            stocks, f = copies.copy(), links.copy()
            permute(stocks,f,weak,cycle)
            returns = (stocks == base and f == field)
            total_joint_symmetric += parity*returns
            if list(order) == b:
                total_symmetric += returns
            # Reverse both coherent routes and require every intermediate observer's flux to return.
            permute(stocks,f,weak,cycles[-i % 3])
            undo = [order.index(k) for k in b]
            permute(stocks,f,colours,undo)
            assert stocks == base and f == field
    colour_prob = F(total_colour,6)
    doublet_prob = 1-F(total_symmetric,3)
    joint_prob = colour_prob-F(total_joint_symmetric,18)
    assert joint_prob == colour_prob*doublet_prob
    return colour_prob, doublet_prob, joint_prob


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    args = parser.parse_args()
    fixture = json.loads((LAW / "openwave/row_02/electron_weighing/free_scale/words.json").read_bytes())
    graph, pins, records = survey(args.run,fixture["sites"])
    count, hits = catalogue(graph, records)
    common = set.intersection(*map(set,hits))
    hub, = [x for x in common if set(pins[x]) == common-{x}]
    weak = pins[hub]
    assert [records[x][1] for x in weak] == [-3,-3,0]
    assert all(records[x][2] == 1 for s in hits for x in s)  # Every site had an original held-code single.
    cuts = []
    for s in hits:
        colours = [x for x in s if records[x][1] == 1]
        p1,p2,p12 = comparison(graph,s,weak,colours,records,fixture["colour_owners"])
        colours_read = [records[x][3] for x in colours]
        assert p1 == (F(1,6) if len(set(colours_read)) == 3 else 0)
        assert p2 == F(2,3)
        cuts.append(dict(colour_owners=colours, replayed_colour_labels=colours_read,
                         graph_diameter=nx.diameter(graph.subgraph(s)), colour_singlet=str(p1),
                         weak_doublet=str(p2), joint=str(p12)))
    # A charge-only detector sums the 27 equally likely colour words of independent held-code singles.
    charge_only = sum(F(1,6) for x in product(range(3),repeat=3) if len(set(x)) == 3)/27
    priority = min((c for c in cuts if F(c["joint"])),key=lambda c: (c["graph_diameter"],c["colour_owners"]))
    print(json.dumps(dict(run=args.run.name, release="20261203-electric-seams-v1", manifest_sha256=MANIFEST,
        owners=len(graph), all_enrolled_contacts_within_owners=graph.number_of_edges(),
        connected_six_site_supports=count, exact_charge_and_load_matches=len(cuts),
        hub=hub, weak_owners_in_native_slot_order=weak, weak_shot_zero_charge_thirds=[records[x][1] for x in weak],
        all_matching_sites_have_original_held_code_single=True, colour_dressings=cuts,
        basis_resolved_joint_counts=dict(Counter(c["joint"] for c in cuts)),
        charge_only_colour_singlet=str(charge_only), charge_only_joint=str(charge_only*F(2,3)),
        representative_by_diameter_then_address=priority,
        note="The archive retains the coarse charge. The extra colour comparison uses the published shot-zero basis sampler on matched preparations. All coherent flags and balanced fields below that cut are commissioned."),
        indent=2))


if __name__ == "__main__":
    main()
