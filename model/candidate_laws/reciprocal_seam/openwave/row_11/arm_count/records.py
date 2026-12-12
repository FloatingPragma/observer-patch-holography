"""Use the native electric comparisons on each sharp term in a fresh preparation."""

from itertools import combinations, product

import networkx as nx
import sympy as sp

from model.candidate_laws.reciprocal_seam import electric


def observe(data, words, signal):
    tree = nx.DiGraph(data["tree"])
    assert nx.is_arborescence(tree)
    plain = tree.to_undirected()
    sites = data["sites"]
    contacts = data["contacts"]
    edges = [(a, b) for _, a, b, _ in contacts]
    interior = set(tree) - set(data["exterior"])
    assert (
        len(edges) == 44
        and len(interior) == 22
        and nx.is_connected(plain.subgraph(interior))
    )
    # Order the reference colours as in the central apparatus.
    positives = [
        1569394671,
        1569394668,
        1569394582,
        1569394670,
        1569394682,
        1569394683,
        1569394680,
        1569394632,
        1569394635,
        1569394681,
        1569394686,
        1569394687,
        *data["exterior"],
    ]
    base = dict.fromkeys({x for a, b in edges for x in (a, b)}, 4)
    base.update((x, 1 + i % 3) for i, x in enumerate(positives))
    base[sites[4]] = 5
    below = {(a, b): nx.descendants(tree, b) | {b} for a, b in tree.edges}

    def prepare(labels):
        charges = {x: electric.CHARGE_THIRDS[q] for x, q in labels.items()}
        field = electric.ElectricField(
            edges,
            {edge: -sum(charges[x] for x in nodes) for edge, nodes in below.items()},
        )
        assert field.divergence() == charges
        assert field.enclosed(interior) == -3 and field.enclosed(data["exterior"]) == 3
        return field

    def apply(a, b, term):
        field.apply_term(a, b, term)
        labels[a], labels[b] = term.left, term.right

    def exchange(a, b):
        path = nx.shortest_path(plain, a, b)
        walk = list(zip(path, path[1:]))
        for x, y in walk + walk[:-1][::-1]:
            apply(x, y, electric.swap_term(labels[x], labels[y], field.read(x, y)))

    def signature():
        return tuple(labels.items()), tuple(field.read(a, b) for a, b in edges)

    def squares():
        readings = [field.read(a, b) for a, b in edges]
        assert all(
            q == -field.read(b, a) and int(q) == q for q, (a, b) in zip(readings, edges)
        )
        assert field.enclosed(interior) == -3
        return sum(int(q) ** 2 for q in readings)

    columns = {}
    inputs = []
    prices = []
    shifted = []
    for i, w in enumerate(words):
        labels = dict(base)
        labels.update((x, 4 if j in w else 5) for j, x in enumerate(sites))
        inputs.append(dict(labels))
        field = prepare(labels)
        columns[signature()] = i
        prices.append(squares())
        exchange(1569394682, 1569394669)
        expected = prepare(labels)
        assert all(expected.read(a, b) == field.read(a, b) for a, b in edges)
        shifted.append(squares())
    assert len(columns) == 126

    swaps = {}
    for i, j in combinations(range(9), 2):
        entries = {}
        for k, source in enumerate(inputs):
            labels = dict(source)
            field = prepare(labels)
            exchange(sites[i], sites[j])
            target = columns[signature()]
            wanted = tuple(
                sorted(j if a == i else i if a == j else a for a in words[k])
            )
            assert words[target] == wanted
            entries[target, k] = 1
        swaps[i, j] = sp.SparseMatrix(126, 126, entries)

    opening = dict(base)
    forks = []
    for i in (0, 2, 5, 7):
        a, b = sites[i : i + 2]
        (fork,) = tree.predecessors(a)
        assert tree.has_edge(fork, b)
        opening[b], opening[fork], opening[a] = opening[fork], 6, 0
        forks.append((fork, a, b))
    required = {tuple(sorted((fork, a))) for fork, a, b in forks}
    actual = [edge for edge in contacts if edge[-1] == 1]
    assert [row[0] for row in actual] == [11, 19]
    assert not any((a, b) in required for _, a, b, _ in actual)
    expected = [(r, a, b) for r, a, b, _ in contacts if (a, b) in required]
    assert [r for r, a, b in expected] == [1, 3, 17, 17]
    load = {x: 0 if v == 0 else 2 if v == 6 else 1 for x, v in opening.items()}
    mismatches = [
        x
        for x, q, _, _ in data["opening_load_opening_charge_final_charge"]
        if q != load[x]
    ]
    assert mismatches

    branches = {}
    for picks in product(range(4), repeat=4):
        labels = dict(opening)
        field = prepare(labels)
        strict = []
        collar = []
        sign = 1
        for r, a, b, _ in contacts:
            terms = electric.repair_terms(labels[a], labels[b], field.read(a, b))
            if len(terms) == 1:
                (term,) = terms
                assert term.amplitude == 1 and term.collar is None
            else:
                assert len(terms) == 4
                term = terms[picks[len(strict)]]
                assert abs(term.amplitude) == sp.Rational(1, 2)
                sign *= int(term.amplitude * 2)
                strict.append((r, a, b))
                collar.append(term.collar)
            apply(a, b, term)
        assert strict == expected
        for fork, a, b in forks:
            exchange(fork, b)
        column = columns[signature()]
        bucket = branches.setdefault(tuple(collar), {})
        assert column not in bucket
        bucket[column] = sign
    assert len(branches) == 16
    rel = {
        int(signal[i]) * s for choices in branches.values() for i, s in choices.items()
    }
    assert (
        len(rel) == 1 and 0 not in rel and all(len(d) == 16 for d in branches.values())
    )
    return dict(
        archived_strict=actual,
        opening_load_changes=mismatches,
        fresh_opening=sorted(opening.items()),
        fresh_strict=expected,
        collars=len(branches),
        words_per_collar=16,
        global_sign=rel.pop(),
        cut_thirds=-3,
        exchange_columns=len(swaps) * len(columns),
        squares=prices,
        shifted_squares=shifted,
    ), swaps
