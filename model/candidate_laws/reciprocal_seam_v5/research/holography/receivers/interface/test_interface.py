"""Tiny controls for omitted first slots, cardinality, composition and tie shifts."""

import json
from fractions import Fraction
from itertools import combinations

import pytest

from . import small

# The reciprocal slots at the destination are deliberately reversed.
GRAPH = {
    0: {1: 0, 2: 1},
    1: {0: 1, 3: 0},
    2: {0: 0, 3: 1},
    3: {1: 1, 2: 0, 4: 2},
    4: {3: 0},
}
TRUTH = {0: (0, 3), 1: (1, 0), 2: (1, 1), 3: (2, 0), 4: (3, 0)}


def subsets(points):
    for n in range(len(points) + 1):
        for s in combinations(sorted(points), n):
            yield set(s)


def test_every_seed_set():
    assert small.solve(GRAPH, set(GRAPH), {0: (0, 3)}) == TRUTH
    for keep in subsets(GRAPH):
        if 0 not in keep:
            continue
        times, marks = small.needs(GRAPH, keep, TRUTH)
        target = {x: TRUTH[x] for x in keep}
        for seeds in subsets(keep):
            answer = small.solve(GRAPH, keep, {s: TRUTH[s] for s in seeds})
            assert (answer == target) == (marks <= seeds)
            correct = all(x in answer and answer[x][0] == target[x][0] for x in keep)
            assert correct == (times <= seeds)


def test_slot_tie():
    keep = {0, 2, 3, 4}
    assert small.needs(GRAPH, keep, TRUTH) == ({0}, {0, 3})
    for error in (Fraction(1, 2**40), Fraction(49, 100)):
        right = small.solve(GRAPH, keep, {0: TRUTH[0], 3: (2 - error, 0)})
        wrong = small.solve(GRAPH, keep, {0: TRUTH[0], 3: (2 + error, 0)})
        assert right[4] == (3 - error, 0) and wrong[4] == (3, 1)
        assert all(
            round(right[x][0]) == round(wrong[x][0]) == TRUTH[x][0] for x in keep
        )


def test_imports_compose():
    outer = {0, 2, 3, 4}
    first = small.solve(GRAPH, outer, {0: TRUTH[0], 3: TRUTH[3]})
    for inner in subsets(outer):
        rim = {x for x in inner if x == 0 or GRAPH[x].keys() - inner}
        again = small.solve(GRAPH, inner, {x: first[x] for x in rim})
        assert again == {x: TRUTH[x] for x in inner}


@pytest.mark.skipif(
    not small.DEFAULT.is_dir(), reason="Requires the mounted Level 1 archive"
)
def test_small_v5():
    evidence = small.check(small.DEFAULT)
    assert evidence == json.loads((small.HERE / "small.json").read_text())
    assert evidence["counts"]["slot_only"] == 6


def test_level202_counts():
    receipt = json.loads((small.HERE.parent / "surface.json").read_text())
    assert (
        receipt["manifest_sha256"]
        == "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
    )
    raw = receipt["results"]
    assert raw["interface"] == 26745
    assert len(raw["panels"]) == 7
    for j, (only, all_seeds) in enumerate(raw["panels"]):
        assert (
            all_seeds["positive_minima"]
            == all_seeds["outside_supplied_first"]
            == (497 if j < 4 else 0)
        )
        assert all_seeds["version_errors"] == all_seeds["port_errors"] == 0
        assert only["version_errors"] == (759 if j < 4 else 0)


def test_first_exit_and_other_root():
    for root in GRAPH:
        full = small.solve(GRAPH, set(GRAPH), {root: (0, 3)})
        for keep in subsets(GRAPH):
            if root not in keep or keep == set(GRAPH):
                continue
            local = small.solve(GRAPH, keep, {root: (0, 3)})
            cut = min(v[0] + 1 for x, v in local.items() if GRAPH[x].keys() - keep)
            assert cut == min(full[y][0] for y in GRAPH.keys() - keep)
            assert {x: v for x, v in local.items() if v[0] < cut} == {
                x: v for x, v in full.items() if v[0] < cut
            }
        for L in range(TRUTH[root][0], 4):
            ball = {x for x, v in TRUTH.items() if v[0] <= L}
            local = small.solve(GRAPH, ball, {root: (0, 3)})
            for x, v in full.items():
                if v[0] + TRUTH[root][0] <= L:
                    assert local[x] == v
