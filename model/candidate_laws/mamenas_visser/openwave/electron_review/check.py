"""Independent exact checks on the four disputed readings. Uses no model or author code."""
import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import dist, isclose, prod, sqrt
from pathlib import Path

W = Path(__file__).resolve().parents[1]


def saved(relative):
    return json.loads((W / relative / "results.json").read_bytes())


def separated_walk():
    # Build the icosahedral graph from edge length, independently of stored port indices.
    golden = (1 + sqrt(5)) / 2
    points = []
    for a, b in product((-1, 1), repeat=2):
        points.extend([(0, a, b * golden), (a, b * golden, 0), (b * golden, 0, a)])
    edges = [e for e in combinations(range(12), 2) if isclose(dist(*(points[i] for i in e)), 2)]
    assert len(edges) == 30
    start = edges[0]
    weights = {start: 1}
    for _ in range(60):
        new = defaultdict(int)
        for sites, count in weights.items():
            new[sites] += 30 * count
            for a, b in edges:
                exchange = {a: b, b: a}
                dest = tuple(sorted(exchange.get(site, site) for site in sites))
                new[dest] += count
        weights = new
    whole = 60**60
    assert sum(weights.values()) == whole
    observed = saved("row_02/native_flight")["exact"]["daughters"]["retained"]["60"]
    at_home = F(weights[start], whole)
    adjacent = F(sum(weights[e] for e in edges), whole)
    assert isclose(at_home, observed["same_word"], rel_tol=1e-12)
    assert isclose(adjacent, observed["adjacent"], rel_tol=1e-12)
    return float(at_home), float(adjacent)


def endpoint_returns():
    # Unnormalized local pure preparations, cyclic permutations of (4,1,1), all norm squared 18.
    local = [(4, 1, 1), (1, 4, 1), (1, 1, 4)]
    checks = []
    for x, y in product(local, repeat=2):
        overlap = F(sum(a * b for a, b in zip(x, y, strict=True)), 18)
        p = (1 - F(2, 3) * overlap**2) ** 2
        checks.append(p)
    assert checks.count(F(1, 9)) == 3 and checks.count(F(25, 36)) == 6
    mean = sum(checks) / 9
    assert mean == F(1, 2)
    # A single real polarized qutrit at A, tracial B. Only |00> changes into
    # (|00> - 2|11> - 2|22>)/3 in the singlet reflection.
    marginals = [[F(v, 27) for v in t] for t in ((19, 4, 4), (1, 13, 13))]
    sign = [(1 + sum(x*x for x in spectrum)) / 2 for spectrum in marginals]
    raw = saved("row_04/endpoint_witness")
    assert list(map(str, sign)) == raw["first_incident_contact_home_neighbour_background"]["reflection"][:2]
    return [str(x) for x in sign], str(mean)


def pentagon():
    run = saved("row_06/coherent_ring")
    admitted = {"material": 0, "half_standard": 0}
    for lab in run["labs"]:
        for arm, banks in lab["angular"].items():
            for bank in banks:
                for outcome, count in bank.items():
                    parts = outcome.split("/")
                    if len(parts) != 3:
                        continue
                    assert parts[2].isdigit()
                    if int(parts[2]) % 2 != int(arm == "half_standard"):
                        assert count == 0
                    admitted[arm] += count
        for arm, rows in lab["cyclic"].items():
            for row in rows:
                # Adjacent real rays share only site j+1, giving overlap s_j/2.
                expected = F(prod(row["signs"]), 32) if arm == "coherent/X" else F(0)
                assert row["born"] == expected
                plus, minus = row["plus_minus"]
                measured = F(plus-minus, plus+minus)
                assert abs(measured - expected) < row["radius"]
    return admitted


def fringe(edges, graded, deposit):
    # Enumerate paths with two temporary bookkeeping labels A,B. At the end both
    # physical polarizations are identical. A graded permutation records their parity.
    result = {}
    for phase in (1, -1):
        weighted = F(0)
        for signs in product((1, -1), repeat=3):
            amplitudes = defaultdict(int)
            for moves in product((0, 1), repeat=3):
                sites = ["A", "B", "v"]
                amplitude = phase if moves[0] else 1
                for (a, b), step, sign in zip(edges, moves, signs, strict=True):
                    if step:
                        sites[a], sites[b] = sites[b], sites[a]
                        amplitude *= sign
                if sites[2] == "v":
                    if graded and sites[0] == "B":
                        amplitude *= -1
                    amplitudes[moves[0] if deposit else None] += amplitude
            weighted += prod(signs) * F(sum(x*x for x in amplitudes.values()), 64)
        result[phase] = weighted
    return 2 * (result[1] - result[-1])


def face():
    run = saved("row_07/coherent_face")
    orientation = ((0, 2), (0, 1), (1, 2))
    for name, edges in (("forward", orientation), ("reverse", orientation[::-1])):
        for arm, expected in (("native", 1), ("exterior_lift", -1), ("location_record", 0)):
            assert fringe(edges, arm == "exterior_lift", arm == "location_record") == expected
            row = run["routes"][name][arm]
            assert row["registered_XY"] == [expected, 0]
            for lab in row["labs"]:
                banks = lab["phase_banks"]
                measured = []
                for bank in (banks[0], banks[2]):
                    total = bank["both"]
                    value = sum(prod(signs) * bins[2] for signs, bins in
                                zip(run["sign_word_order"], bank["sign_word_by_vacancy"], strict=True))
                    measured.append(F(value, total))
                assert abs(2 * (measured[0] - measured[1]) - expected) <= lab["simultaneous_radius"]


if __name__ == "__main__":
    print("OW-02, 60 offers (home, adjacent):", separated_walk())
    print("OW-04, reflection (two signs, nine independent-label mean):", endpoint_returns())
    print("OW-06, admitted integer / half-standard angular readings:", pentagon())
    face()
    print("OW-07, both routes and labs: native +1, location record 0, graded -1.")
