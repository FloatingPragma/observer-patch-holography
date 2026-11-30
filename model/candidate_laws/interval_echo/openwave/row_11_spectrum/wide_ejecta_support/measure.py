"""Count exact native swap paths into a joint charged and neutral terminal read."""

import argparse
from collections import defaultdict
from fractions import Fraction
from functools import cache
from math import factorial
import json
from pathlib import Path

from model.candidate_laws.interval_echo import candidate

from ..wide_vacancy.measure import enrollments


HERE = Path(__file__).resolve().parent
LEVEL = 202


def geometry():
    from strict_history.wide_replay import WideReplay

    models = [WideReplay(LEVEL, digits=digits) for digits in (110, 155)]

    @cache
    def assigned_ports(owner):
        first, second = (model.ports(owner) for model in models)
        assert first == second and len(set(first)) == 3
        return first

    @cache
    def gateways(owner):
        owner_ports = assigned_ports(owner)
        result = {}
        for slot, port in enumerate(owner_ports):
            neighbors = [model.neighbor(LEVEL, owner, slot) for model in models]
            assert neighbors[0] == neighbors[1]
            other, reciprocal = neighbors[0]
            assert all(
                model.neighbor(LEVEL, other, reciprocal) == (owner, slot)
                for model in models
            )
            result[port] = 12 * other + assigned_ports(other)[reciprocal]
        return result

    @cache
    def links(station):
        owner, port = divmod(station, 12)
        first, second = (model.internal[port] for model in models)
        assert first == second and len(set(first)) == 5
        internal = tuple(12 * owner + q for q in first)
        remote = gateways(owner).get(port)
        if remote is None:
            return internal
        other, reciprocal = divmod(remote, 12)
        assert gateways(other)[reciprocal] == station
        return (*internal, remote)

    return links, gateways, assigned_ports


def fixture(owner, links, gateways):
    routes = []
    used = {12 * owner + port for port in gateways}
    for port, remote in sorted(gateways.items())[:2]:
        local = 12 * owner + port
        inner = min(s for s in links(local) if s // 12 == owner and s not in used)
        outer = min(s for s in links(remote) if s // 12 == remote // 12)
        used.add(inner)
        routes.append((inner, local, remote, outer))
    assert routes[0][2] // 12 != routes[1][2] // 12
    surplus = min(12 * owner + p for p in range(12) if 12 * owner + p not in used)
    source = (
        tuple(sorted([surplus, *(a for a, _, _, _ in routes)])),
        tuple(sorted(b for _, b, _, _ in routes)),
    )
    terminal = (
        tuple(sorted([surplus, *(c for _, _, c, _ in routes)])),
        tuple(sorted(d for _, _, _, d in routes)),
    )
    return routes, surplus, source, terminal


def shortest_layers(start, links):
    def adjacent(word):
        holes, doubles = map(set, word)
        defects = holes | doubles
        for a in defects:
            for b in links(a):
                if b in defects and a > b:
                    continue
                if (a in holes and b in holes) or (a in doubles and b in doubles):
                    continue
                yield tuple(
                    tuple(sorted(b if v == a else a if v == b else v for v in sites))
                    for sites in (holes, doubles)
                )

    seen = {start}
    rows = [{start: 1}]
    for _ in range(4):
        row = defaultdict(int)
        for word, ways in rows[-1].items():
            for other in adjacent(word):
                if other not in seen:
                    row[other] += ways
        seen.update(row)
        rows.append(row)
    return rows


def locate(station):
    owner, port = divmod(station, 12)
    return [str(owner), port]


def measure(owner):
    links, gateways, assigned_ports = geometry()
    routes, surplus, source, terminal = fixture(owner, links, gateways(owner))
    forward = shortest_layers(source, links)
    backward = shortest_layers(terminal, links)
    path_counts = []
    for length in range(9):
        left, right = forward[length // 2], backward[(length + 1) // 2]
        paths = sum(left[state] * right[state] for state in left.keys() & right.keys())
        path_counts.append(paths)
        if paths:
            break
    assert path_counts == [0] * 8 + [280]
    # Independent ordering within each arm gives two four-swap routes. The
    # coefficient is a check against the complete bidirectional enumeration.
    coefficient = Fraction(paths, (2**length) * factorial(length))
    assert coefficient == Fraction(1, 36864)
    return {
        "owner": str(owner),
        "routes": [[locate(s) for s in route] for route in routes],
        "terminal_charged_port": locate(surplus),
        "source_vacancies": [locate(s) for s in source[0]],
        "source_doubles": [locate(s) for s in source[1]],
        "terminal_vacancies": [locate(s) for s in terminal[0]],
        "terminal_doubles": [locate(s) for s in terminal[1]],
        "geometry_precision_checks": assigned_ports.cache_info().currsize,
        "forward_word_counts": [len(row) for row in forward],
        "backward_word_counts": [len(row) for row in backward],
        "path_counts_up_to_first_arrival": path_counts,
        "first_nonzero_amplitude_order": length,
        "leading_terminal_probability_coefficient": str(coefficient**2),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    law = candidate.native_law
    generator = law.seam_term(candidate.KAPPA)
    for start, (a, b) in enumerate(law.SRC):
        moves = {
            end: generator[end, start]
            for end in range(law.N_SRC)
            if end != start and generator[end, start]
        }
        expected = {} if a == b else {law.SRC.index((b, a)): -0.5}
        assert moves == expected
    result = {
        "level": LEVEL,
        "reference": "All registered links open, blank collars and unit-filled host",
        "geometry_digits": [110, 155],
        "enrollment_root_faces": [1, 7],
        "runs": [measure(owner) for owner in enrollments()[:2]],
    }
    path = HERE / "results.json"
    if args.write:
        with path.open("x") as stream:
            stream.write(json.dumps(result, indent=2) + "\n")
    elif result != json.loads(path.read_bytes()):
        raise SystemExit("Wide two-receiver support certificate differs")
    print(
        "Two level-202 owners: first terminal support at order 8, 280 shortest paths each."
    )


if __name__ == "__main__":
    main()
