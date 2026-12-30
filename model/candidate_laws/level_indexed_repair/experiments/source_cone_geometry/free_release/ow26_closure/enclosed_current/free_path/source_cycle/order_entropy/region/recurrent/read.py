"""Read the four local door surveys and verify the boundary count and its price."""

from collections import Counter, defaultdict
from fractions import Fraction
import gzip
from itertools import combinations, product
import json
from math import log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
NATIVE_RECORDS = run_path(str(HERE.parents[2] / "read.py"))
SIGNATURES = set(product(range(3), repeat=4))
DOOR_PAIRS = set(product(range(3), repeat=2))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def door(shot, u):
    assert shot["payer"] == u and shot["units"] == shot["loss"] == 1
    words = bytes.fromhex(shot["words"][str(u)])
    assert words and words[0] < 3
    return words[0]


def transitions(panel, cases):
    sites = panel["sites"]
    assert sites == [0, 7, 33, 65]
    zero = dict.fromkeys(sites, 0)
    read = NATIVE_RECORDS["discharge"]
    moves, paths = {}, {}
    for name, steps in cases.items():
        shots = [step["payment"] for step in steps]
        before = tuple(door(s, u) for u, s in zip(sites, shots, strict=True))
        assert before == tuple(map(int, name)) and before not in moves
        initial = NATIVE_RECORDS["State"](
            dict(zip(sites, before, strict=True)), dict.fromkeys(sites, 1), zero, zero
        )
        destinations = {}
        for u, step in zip(sites, steps, strict=True):
            following, route = read(panel, initial, step["payment"])
            assert following.stock == initial.stock
            survey = step["after"]
            after = tuple(door(s, v) for v, s in zip(sites, survey, strict=True))
            assert after == tuple(following.hand[v] for v in sites)
            routes = []
            for paid in survey:
                end, checked = read(panel, following, paid)
                assert end.stock == initial.stock
                routes.append(checked)
            destinations[u] = after
            paths[before, u] = route, tuple(routes)
        moves[before] = destinations
    assert moves.keys() == SIGNATURES
    return moves, paths


def reachable(start, moves, donors):
    seen = {start}
    queue = [start]
    while queue:
        state = queue.pop()
        for u in donors:
            target = moves[state][u]
            if target not in seen:
                seen.add(target)
                queue.append(target)
    return seen


def last_arrows(panel, signature):
    return {
        u: panel["doors"][str(u)][(next_door - 1) % 3]
        for u, next_door in zip(panel["sites"], signature, strict=True)
    }


def partition(panel, moves):
    sites = panel["sites"]
    reaches = {s: reachable(s, moves, sites) for s in moves}
    # The intersection contains every state reachable from all 81 settings.
    recurrent = set.intersection(*reaches.values())
    assert len(recurrent) == 54
    assert all(reaches[s] == recurrent for s in recurrent)
    # Every other state can leave, and none can then be revisited from the class.
    for s in moves:
        arrows = last_arrows(panel, s)
        leaf = arrows[0]
        assert leaf in sites[1:] and arrows[leaf] in (0, panel["sink"])
        assert (s in recurrent) == (arrows[leaf] == panel["sink"])
    assert all({moves[s][u] for s in recurrent} == recurrent for u in sites)
    # An exact unit column sum for each bijection gives the uniform
    # stationary vector for every state-independent mixture. If some donors
    # have zero weight, count the closed orbits on the 54-state class.
    orbits = {}
    for n in range(1, len(sites) + 1):
        for allowed in combinations(sites, n):
            parts = {frozenset(reachable(s, moves, allowed)) for s in recurrent}
            assert sum(map(len, parts)) == len(recurrent)
            orbits[allowed] = len(parts)
    assert orbits[tuple(sites)] == 1
    return recurrent, orbits


def chronology(panel, walks, moves, paths, recurrent):
    sites = panel["sites"]
    zero = dict.fromkeys(sites, 0)
    read = NATIVE_RECORDS["discharge"]
    actual = {}
    for name, records in walks.items():
        signature = tuple(map(int, name))
        at = signature
        state = NATIVE_RECORDS["State"](
            dict(zip(sites, at, strict=True)), dict.fromkeys(sites, 1), zero, zero
        )
        counts = Counter()
        last = {}
        for u, shot in zip((7, 7, 33, 33, 65, 65), records["sequence"], strict=True):
            assert shot["payer"] == u and shot["units"] == shot["loss"] == 1
            state, route = read(panel, state, shot)
            assert route == paths[at, u][0]
            at = moves[at][u]
            for h, d in route:
                last[h] = d
                counts[h] += 1
        surveys = records["after"]
        assert at == tuple(door(s, u) for s, u in zip(surveys, sites, strict=True))
        for s in surveys:
            read(panel, state, s)
        assert at in recurrent and (at == signature) == (signature in recurrent)
        if at == signature:
            assert counts == dict.fromkeys(sites, 3)
            recorded = tuple(last[u] for u in sites)
            assert recorded == tuple((x - 1) % 3 for x in signature)
            actual[signature] = recorded
    assert actual.keys() == recurrent and len(walks) == len(moves)
    return actual


def boundary(panel, recurrent, interior_leaf, measured_last):
    sites = panel["sites"]
    exterior = [u for u in sites[1:] if u != interior_leaf]
    # Keys are actual centre recipient and the interior leaf's last door
    # number. Each value is a pair of distinct numbered exterior doors,
    # including distinct paid outlets that empty into the same collector.
    recurrent_pairs = defaultdict(set)
    transient_pairs = defaultdict(set)
    for signature in SIGNATURES:
        phases = measured_last.get(signature, tuple((x - 1) % 3 for x in signature))
        last = dict(zip(sites, phases, strict=True))
        centre = last_arrows(panel, signature)[0]
        grouping = recurrent_pairs if signature in recurrent else transient_pairs
        grouping[centre, last[interior_leaf]].add(tuple(last[u] for u in exterior))
    reciprocal = panel["doors"][str(interior_leaf)].index(0)
    for centre in sites[1:]:
        for d in range(3):
            key = (centre, d)
            if centre == interior_leaf:
                expected = set() if d == reciprocal else DOOR_PAIRS
            else:
                outer = exterior.index(centre)
                back = panel["doors"][str(centre)].index(0)
                expected = {pair for pair in DOOR_PAIRS if pair[outer] != back}
            assert recurrent_pairs[key] == expected
            assert transient_pairs[key] == DOOR_PAIRS - expected
    inner_cases = Counter()
    multiplicity = {}
    for (centre, _), pairs in recurrent_pairs.items():
        if pairs:
            crossed = centre != interior_leaf
            inner_cases[crossed] += 1
            multiplicity[crossed] = len(pairs)
    assert inner_cases == {False: 2, True: 6} and multiplicity == {False: 9, True: 6}
    inside, outside = (inner_cases[c] * multiplicity[c] for c in (False, True))
    p = Fraction(outside, inside + outside)
    # Entropy derivatives in nats are logarithms of these exact rational factors.
    interior_factor = (1 - p) * inner_cases[True] / (p * inner_cases[False])
    exterior_factor = Fraction(multiplicity[True], multiplicity[False])
    assert (p, interior_factor, exterior_factor) == (
        Fraction(2, 3),
        Fraction(3, 2),
        Fraction(2, 3),
    )
    assert interior_factor * exterior_factor == 1
    sample = next(d for d in range(3) if d != reciprocal)
    noncross = sorted(recurrent_pairs[interior_leaf, sample])
    crossing = sorted(recurrent_pairs[exterior[0], sample])
    return exterior, sample, noncross, crossing


def main():
    panels = load(HERE.parents[2] / "books.json.gz")
    data = load(HERE / "books.json.gz")
    walks = load(HERE / "cycles.json.gz")
    assert (
        data.keys()
        == walks.keys()
        == panels.keys()
        == {"1477/0", "1477/1", "2026/0", "2026/1"}
    )
    reference = None
    for key in sorted(data):
        panel = panels[key]
        moves, paths = transitions(panel, data[key])
        recurrent, orbits = partition(panel, moves)
        previous = chronology(panel, walks[key], moves, paths, recurrent)
        samples = [
            boundary(panel, recurrent, leaf, previous) for leaf in panel["sites"][1:]
        ]
        signatures = (moves, paths, recurrent, orbits, samples)
        if reference is None:
            reference = signatures
            print("Closed orbits on the recurrent class by allowed buyers:", orbits)
            for leaf, (exterior, d, nine, six) in zip(
                panel["sites"][1:], samples, strict=True
            ):
                print(f"Interior 0/{leaf}, local last door {d}, exterior {exterior}:")
                print(f"  0 last paid {leaf}: {nine}")
                print(f"  0 last paid {exterior[0]}: {six}")
        else:
            assert signatures == reference
        print(
            key,
            "81 surveyed; 54 recurrent, four permutations, 324 measured transitions",
        )
    print("Crossing probability 2/3; slopes +ln(3/2) and -ln(3/2); |slope| =", log(1.5))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
