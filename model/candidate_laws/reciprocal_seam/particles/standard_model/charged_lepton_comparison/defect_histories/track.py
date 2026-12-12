"""Follow the difference between two primary repair histories, and test how an endpoint reads a tag."""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import networkx as nx

from ..... import electric
from ..weak_reactions.cascade import CAMERA, RUNS, check_kernel, local_rows, records
from .current import compare

HERE = Path(__file__).resolve().parent
# Vacancy / upper / lower / determinant are codes 0 / 4 / 5 / 6 in both kernels.
LOAD = (0, 1, 1, 1, 1, 1, 2)
UPPER, LOWER = 4, 5


def groups(camera, graph):
    """A one-site clamp only removes possible strict events. Certify the whole dependency set."""
    out = nx.Graph()
    boundary = set()
    for site, _, _, _, peers, back, words, ranks, outward, _ in camera:
        if not any(ranks):
            continue
        label = graph.nodes[site]["opening"]
        if LOAD[label] != 1:
            out.add_node(site, stock=label)
        for i, (peer, rank) in enumerate(zip(peers, ranks)):
            if not rank:
                continue
            if peer is None:
                boundary.add(site)
                continue
            row = graph.nodes[peer]["record"]
            slot = back[i]
            assert row[4][slot] == site and row[5][slot] == i
            assert row[7][slot] == rank and row[8][slot] == -outward[i]
            word = words[i]
            assert row[6][slot] == (word & 240) + 4 * (word & 3) + ((word >> 2) & 3)
            if site < peer and {label, graph.nodes[peer]["opening"]} == {0, 6}:
                out.add_edge(site, peer, rank=rank, archived=(word >> 4) == 1)
    for sites in nx.connected_components(out):
        yield out.subgraph(sites), bool(sites & boundary)


def order(group):
    return sorted(
        (e["rank"], min(a, b), max(a, b)) for a, b, e in group.edges(data=True)
    )


def replay(group, marks=()):
    # Use joint sharp columns here. Every term of one service has the same load output.
    stock = {
        x: LOWER if x in marks else data["stock"] for x, data in group.nodes(data=True)
    }
    strict = set()
    for rank, a, b in order(group):
        left, right = stock[a], stock[b]
        result = electric.repair_terms(left, right)
        assert len({(LOAD[t.left], LOAD[t.right]) for t in result}) == 1
        first = result[0]
        stock[a], stock[b] = first.left, first.right
        if first.collar is not None:
            strict.add((rank, a, b))
    # Independent reconstruction by accepting disjoint candidates in appointment order.
    unused = set(group) - set(marks)
    expected = set()
    for contact in order(group):
        _, a, b = contact
        if a in unused and b in unused:
            unused.difference_update([a, b])
            expected.add(contact)
    assert strict == expected
    return strict, {x: LOAD[s] for x, s in stock.items()}


def trajectory(source, reference, changed):
    old, base = reference
    other, after = changed
    path, ranks = [source], []
    for rank, a, b in sorted(old ^ other):
        assert path[-1] in (a, b)
        path.append(b if path[-1] == a else a)
        ranks.append(rank)
    assert len(set(path)) == len(path) and len(set(ranks)) == len(ranks)
    assert [x for x in base if base[x] != after[x]] == [path[-1]]
    return path, ranks


def snapshots(graph, path, changes=None):
    """Reconstruct both endpoints after each primary service on this path."""
    loads = [LOAD[(changes or {}).get(x, graph.nodes[x]["opening"])] for x in path]
    prefix = [loads.copy()]
    strict = []
    for rank, i in sorted(
        (graph[a][b]["rank"], i) for i, (a, b) in enumerate(zip(path, path[1:]))
    ):
        if abs(loads[i] - loads[i + 1]) == 2:
            strict.append(rank)
            loads[i : i + 2] = [1, 1]
        prefix.append(loads.copy())
    return dict(loads=prefix, strict_ranks=strict)


def census(camera, graph):
    sizes, hops, vanished, survived = Counter(), Counter(), Counter(), Counter()
    missing, longest, example, accepted = Counter(), [], None, 0
    for group, clipped in groups(camera, graph):
        if clipped:
            missing[len(group)] += 1
            continue
        sizes[len(group)] += 1
        actual = replay(group)
        archived = {
            (edge["rank"], min(a, b), max(a, b))
            for a, b, edge in group.edges(data=True)
            if edge["archived"]
        }
        assert actual[0] == archived
        accepted += len(archived)
        single = {}
        for site in sorted(group):
            single[site] = replay(group, [site])
            path, ranks = trajectory(site, actual, single[site])
            hops[len(ranks)] += 1
            if len(path) > len(longest):
                longest = path
        for a, b in combinations(sorted(group), 2):
            if group.nodes[a]["stock"] == group.nodes[b]["stock"]:
                continue
            distance = nx.shortest_path_length(group, a, b)
            joint = replay(group, [a, b])
            difference = sum(abs(actual[1][x] - joint[1][x]) for x in group)
            assert difference in (0, 2)
            interaction = any(
                actual[1][x] + joint[1][x] != single[a][1][x] + single[b][1][x]
                for x in group
            )
            if difference == 0:
                vanished[distance] += 1
            else:
                survived[distance] += 1
            assert interaction == (difference == 0)
            if difference == 0 and distance == 3 and len(group) == 4:
                sites = nx.shortest_path(group, a, b)
                if initial(graph, a) == 2 and [
                    graph[x][y]["rank"] for x, y in zip(sites, sites[1:])
                ] == sorted(e[0] for e in order(group)):
                    if example is None or sites < example:
                        example = sites
    assert len(longest) == 5 and hops[4] == 1
    return (
        dict(
            closed_components_by_size=dict(sorted(sizes.items())),
            excluded_components_by_size=dict(sorted(missing.items())),
            verified_strict_contacts=accepted,
            single_clamps_by_handoffs=dict(sorted(hops.items())),
            two_opposite_clamps=dict(
                final_load_difference_vanishes_by_separation=dict(
                    sorted(vanished.items())
                ),
                two_load_differences_survive_by_separation=dict(
                    sorted(survived.items())
                ),
            ),
        ),
        longest,
        example,
    )


def initial(graph, x):
    return LOAD[graph.nodes[x]["opening"]]


def local_ledger(graph, sites):
    """Issue no timing claim. Each edge index is read on its own two reciprocal receipts."""
    receipts = []
    for a, b in zip(sites, sites[1:]):
        row = graph.nodes[a]["record"]
        slot = row[4].index(b)
        right = graph.nodes[b]["record"]
        back = row[5][slot]
        receipts.append(
            dict(
                a=a,
                b=b,
                rank=row[7][slot],
                words=[row[6][slot], right[6][back]],
                electric_thirds=[row[8][slot], right[8][back]],
            )
        )
    return dict(
        sites=sites,
        opening_load=[initial(graph, x) for x in sites],
        services=receipts,
        archived_settled_thirds=[graph.nodes[x]["q"] for x in sites],
    )


def service(word, index, hold=False):
    """On a chain the full flux change is fixed by the prefix charge differences."""
    if hold:
        return {word: 1}
    result = {}
    a, b = word[index : index + 2]
    for term in electric.repair_terms(a, b):
        if term.collar and term.collar[0] == 1:
            continue  # two independently recorded coins, same signed column
        after = word[:index] + (term.left, term.right) + word[index + 2 :]
        assert (
            term.flux
            == electric.CHARGE_THIRDS[after[index]] - electric.CHARGE_THIRDS[a]
        )
        result[after] = 1 if not term.collar else int(2 * term.amplitude)
    return result


def feed(vector, operation):
    sums = Counter()
    for word, value in vector.items():
        for after, weight in operation(word).items():
            sums[after] += weight * value
    return {w: a for w, a in sums.items() if a}


def prepared(graph, sites, changes=None, hold=None):
    initial_word = tuple(
        (changes or {}).get(x, graph.nodes[x]["opening"]) for x in sites
    )
    state = {initial_word: 1}
    for rank, i in sorted(
        (graph[a][b]["rank"], i) for i, (a, b) in enumerate(zip(sites, sites[1:]))
    ):
        state = feed(state, lambda word: service(word, i, hold == rank))
    return state


def norm(vector):
    return sum(v * v for v in vector.values())


def read(vector, index, code):
    return str(
        F(sum(v * v for key, v in vector.items() if key[index] == code), norm(vector))
    )


def odd_terms(word, a, b):
    # Endpoint-only transposition with interior restored. Repeated swaps produce the
    # same tree flux whenever the complete sharp word agrees.
    out = list(word)
    field = [0] * (len(word) - 1)
    for x in [*range(a, b), *range(b - 2, a - 1, -1)]:
        term = electric.swap_term(out[x], out[x + 1], field[x])
        assert term.amplitude == 1
        out[x], out[x + 1], field[x] = term.left, term.right, term.flux
    flow = 0
    for i in range(len(word) - 1):
        flow += electric.CHARGE_THIRDS[out[i]] - electric.CHARGE_THIRDS[word[i]]
        assert flow == field[i]
    return {} if tuple(out) == word else {word: 1, tuple(out): -1}


def odd(vector, a, b):
    selected = feed(vector, lambda word: odd_terms(word, a, b))
    return F(norm(selected), 4 * norm(vector)), selected


def relay(graph, sites, withheld=None):
    state = prepared(graph, sites, hold=withheld)
    assert len(state) == 8 and norm(state) == 8

    # Compare the passing branch with a sharp, dephased ensemble, retaining every refusal.
    def compare(v):
        first, one = odd(v, 1, 2)
        if not first:
            return F(0), F(0)
        second, two = odd(one, 3, 4)
        if not second:
            return F(0), F(0)
        third, _ = odd(two, 0, 5)
        return first * second, first * second * third

    success, marked = compare(state)
    sharp = [compare({w: 1}) for w in state]
    pass_mix = sum(p for p, _ in sharp) / len(state)
    joint_mix = sum(p for _, p in sharp) / len(state)
    ordinary, _ = odd(state, 0, 5)
    assert (success, marked, ordinary, pass_mix, joint_mix) == (
        F(1, 16),
        F(1, 16),
        F(1, 4),
        F(1, 16),
        F(1, 32),
    )
    return dict(
        **local_ledger(graph, sites),
        withheld_contact=withheld,
        input_condition="three coherent strict pairs on fresh replicas",
        endpoint_odd_before_flags=str(ordinary),
        two_flags=str(success),
        refused=str(1 - success),
        endpoint_odd_given_two_flags=str(marked / success),
        sharp_copy_two_flags=str(pass_mix),
        sharp_copy_odd_given_flags=str(joint_mix / pass_mix),
    )


def switches(graph, path):
    bank = {}
    opening = [initial(graph, x) for x in path]
    assert opening == [0, 2, 0, 2, 0]
    for position in (0, 2, 4):
        for code in [UPPER, LOWER]:
            v = prepared(graph, path, {path[position]: code})
            assert len(v) == 4 and all(all(LOAD[q] == 1 for q in w) for w in v)
            bank[position, code] = v
    charged = [bank[i, LOWER] for i in [0, 2, 4]]
    gram = [
        [str(F(sum(a.get(w, 0) * v for w, v in b.items()), 4)) for b in charged]
        for a in charged
    ]
    trials = []
    for position in [0, 2, 4]:
        a, b = (bank[position, code] for code in (UPPER, LOWER))
        baseline = snapshots(graph, path)
        extra = snapshots(graph, path, {path[position]: LOWER})
        differences = [
            [j for j, (x, y) in enumerate(zip(old, new)) if x != y]
            for old, new in zip(baseline["loads"], extra["loads"])
        ]
        assert all(len(x) == 1 for x in differences)
        trials.append(
            dict(
                add_at=path[position],
                endpoint_lower_for_upper=read(a, 4, LOWER),
                **extra,
                excess_positions=[x[0] for x in differences],
                endpoint_lower_for_lower=read(b, 4, LOWER),
                odd_contact_probabilities=[str(odd(b, i, i + 1)[0]) for i in range(4)],
            )
        )
    assert trials[0]["excess_positions"] == [0, 1, 2, 3, 4]
    return (
        dict(
            **local_ledger(graph, path),
            unmodified=snapshots(graph, path),
            extra_single_trials=trials,
            output_load=[1] * 5,
            coherent_material_and_link_gram=gram,
        ),
        charged,
        [bank[i, UPPER] for i in [0, 2, 4]],
    )


def collision(graph, path):
    assert [initial(graph, x) for x in path] == [2, 0, 2, 0]
    # Turn a double into an upper (remove a negative), a vacancy into a lower (add one).
    a, b, c, d = path
    results = []
    for marks in [{}, {a: UPPER}, {d: LOWER}, {a: UPPER, d: LOWER}]:
        v = prepared(graph, path, marks)
        (load,) = {tuple(LOAD[t] for t in w) for w in v}
        flags = [str(odd(v, i, i + 1)[0]) for i in range(3)]
        prefix = snapshots(graph, path, marks)
        assert list(load) == prefix["loads"][-1]
        results.append(
            dict(
                preparation=marks,
                **prefix,
                terminal_load=load,
                lower_probability=[read(v, i, LOWER) for i in range(4)],
                odd_contacts=flags,
            )
        )
    assert results[0]["terminal_load"] == results[3]["terminal_load"]
    assert results[0]["odd_contacts"] != results[3]["odd_contacts"]
    return dict(**local_ledger(graph, path), trials=results)


def main(args):
    verified = check_kernel(args.collider)
    raw = (args.collider / CAMERA).read_bytes()
    assert sha256(raw).hexdigest() == verified["camera"]
    camera = json.loads(raw)["nodes"]
    if args.archive:
        local_rows(args.archive, camera)
    graph, _, _, _ = records(camera)
    for row in camera:
        if row[0] in graph:
            graph.nodes[row[0]]["record"] = row
    survey, track, meeting = census(camera, graph)
    first = [1569393267, *track]
    assert [graph[a][b]["rank"] for a, b in zip(first, first[1:])] == [
        10,
        9,
        35,
        36,
        37,
    ]
    # This ordinary three-birth chain tests the same prediction without a withheld service.
    test = [1569392750, 1569392745, 1569392747, 1569392744, 1569392756, 1569392724]
    which, charged, neutral = switches(graph, track)
    current = compare(graph, track, args.collider, verified["wasm"], charged, neutral)
    return dict(
        release="20261203-electric-seams-v1",
        manifests=RUNS,
        owners=len(camera),
        digests={k: verified[k] for k in ("camera", "wasm", "reader")},
        survey=survey,
        longest=which,
        weak_response=current,
        opposite_inputs=collision(graph, meeting),
        paired_reference=relay(graph, first, 9),
        ordinary_three_births=relay(graph, test),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument(
        "--archive", type=Path, help="Path to the release observations folder"
    )
    parser.add_argument("--verify", action="store_true")
    options = parser.parse_args()
    report = json.dumps(main(options), indent=2) + "\n"
    if options.verify:
        assert report == (HERE / "readings.json").read_text()
        print("Verified primary histories, collisions and two reference transfers.")
    else:
        print(report, end="")
