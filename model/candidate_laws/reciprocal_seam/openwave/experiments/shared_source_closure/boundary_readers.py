"""Compare local and coincident two-ended boundary receivers on the eight source words."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
import json
from math import factorial, prod
from pathlib import Path

from sympy import factorint

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ...row_26.guard_reconstruction import sphere_transfer as sphere
from ..modular_shell_response.guards import compensation_tree
from .native_aperture import depths, initial_field

HERE = Path(__file__).resolve().parent


def read_ports(word, owners, donors, tree, ball, edges, schedule):
    charges = [CHARGE_THIRDS[x] for x in word]
    _, initial = initial_field(charges, owners, donors, tree, ball, edges)
    stocks = {v: 1 for v in donors[: -sum(charges)]}
    stocks.update(zip(owners, word, strict=True))
    ports = [
        (stocks.get(a, 4), stocks.get(b, 4), flux, None)
        for (a, b), flux in zip(edges, initial, strict=True)
    ]
    branches = [(stocks, [(visit,) for visit in ports], Q(1))]
    for step, (a, b) in enumerate([*schedule, schedule[0], schedule[0]]):
        after = []
        e = tuple(sorted((a, b)))
        for before, histories, p in branches:
            incoming = histories[edges.index(e)][-1][2] if e in edges else 0
            orientation = 1 if e[0] == a else -1
            args = before[a], before[b], orientation * incoming
            terms = repair_terms(*args) if step < len(schedule) else (swap_term(*args),)
            for term in terms:
                state = before | {a: term.left, b: term.right}
                new = []
                for bond, visits in zip(edges, histories, strict=True):
                    u, v = bond
                    flux = orientation * term.flux if e == bond else visits[-1][2]
                    collar = term.collar if e == bond else None
                    new.append(
                        (*visits, (state.get(u, 4), state.get(v, 4), flux, collar))
                    )
                after.append((state, new, p * Q(term.amplitude) ** 2))
        branches = after
    if sum(p for _, _, p in branches) != 1:
        raise ValueError("Lost a Born branch")
    return [(h, p) for _, h, p in branches]


def odd(visit):
    # The controlled full exchange and its reference yield the odd probability
    # on a sharp input. Include the electric coordinate in the return overlap.
    u, v, flux, _ = visit
    out = swap_term(u, v, flux)
    same = (out.left, out.right, out.flux) == (u, v, flux)
    return Q(1 - int(same), 2)


def forest(edges):
    nodes = {u for edge in edges for u in edge}
    pieces = []
    while nodes:
        found = {min(nodes)}
        while True:
            other = {v for e in edges if found.intersection(e) for v in e}
            if other == found:
                break
            found = other
        sites = sorted(found)
        bonds = tuple((sites.index(a), sites.index(b)) for a, b in edges if a in found)
        if len(bonds) != len(sites) - 1:
            raise ValueError("A cyclic cut can support extra current records")
        pieces.append((sites, bonds))
        nodes -= found
    return pieces


@cache
def orbit(bonds, opening):
    # Check that exchanges returning the same final stocks also return the
    # same electric record, even when the orders differ.
    pending = [opening]
    seen = {opening: (0,) * len(bonds)}
    while pending:
        stocks = pending.pop()
        for k, (i, j) in enumerate(bonds):
            flux = list(seen[stocks])
            term = swap_term(stocks[i], stocks[j], flux[k])
            new = list(stocks)
            new[i], new[j], flux[k] = term.left, term.right, term.flux
            key, value = tuple(new), tuple(flux)
            if key in seen:
                if seen[key] != value:
                    raise ValueError("Stock return left an extra electric record")
            else:
                seen[key] = value
                pending.append(key)
    expected = factorial(len(opening)) // prod(
        factorial(n) for n in Counter(opening).values()
    )
    if len(seen) != expected:
        raise ValueError("Missing reachable boundary comparison")
    return len(seen)


def evaluate(archive, cut, source, small):
    at = sphere.services(sphere.mounted_rows(archive, cut))
    owners = source["owners"]
    if not sphere.is_source(sphere.TARGET, at):
        raise ValueError("Wrong causal source")
    ball = set(depths(small["chosen_home"], at, small["radius"]))
    edges = sorted(
        {tuple(sorted((u, v))) for u in ball for v in at(u) if v not in ball}
    )
    if (
        sorted(ball) != small["ball"]
        or list(map(list, edges)) != small["exterior_electric_ports"]
    ):
        raise ValueError("Wrong enrolled receiver")
    schedule = sphere.booking(sphere.TARGET)
    tree, donors = compensation_tree(
        at, owners, {tuple(sorted((a, b))) for a in owners for b in at(a)}
    )
    singles = [(i,) for i in range(len(edges))]
    pairs = list(combinations(range(len(edges)), 2))
    menus = [*singles, *pairs, tuple(range(len(edges)))]
    disjoint = [(i, j) for i, j in pairs if set(edges[i]).isdisjoint(edges[j])]
    signed_histories = {menu: Counter() for menu in menus}
    pieces = forest(edges)
    orbit_slope = [Counter() for _ in range(8)]
    by_arm = {}
    for arm, sign in (("off_diagonal", 1), ("diagonal", -1)):
        if len(source[arm]) != 4:
            raise ValueError("Wrong arm normalization")
        means, coincidences = Counter(), Counter()
        for word in source[arm]:
            for history, weight in read_ports(
                word, owners, donors, tree, ball, edges, schedule
            ):
                p = weight / 4
                for menu, counts in signed_histories.items():
                    counts[tuple(history[i] for i in menu)] += sign * p
                for step in range(len(history[0])):
                    responses = [odd(h[step]) for h in history]
                    stocks = {}
                    for (u, v), h in zip(edges, history, strict=True):
                        stocks[u], stocks[v] = h[step][:2]
                    capacity = prod(
                        orbit(bonds, tuple(stocks[u] for u in sites))
                        for sites, bonds in pieces
                    )
                    for prime, exponent in factorint(capacity).items():
                        orbit_slope[step][int(prime)] += sign * p * exponent
                    for i, r in enumerate(responses):
                        means[i, step] += p * r
                    for i, j in disjoint:
                        coincidences[i, j, step] += p * responses[i] * responses[j]
        by_arm[sign] = means, coincidences

    def tv(menu):
        counts = signed_histories[menu]
        if sum(counts.values()):
            raise ValueError("Unequal arm weights")
        return sum(map(abs, counts.values())) / 2

    plus, minus = by_arm[1], by_arm[-1]
    probes = []
    for (i, j, step), high in plus[1].items():
        low = minus[1][i, j, step]
        if high != low:
            probes.append(
                dict(
                    ports=[i, j],
                    after_services=step,
                    positive=str(high),
                    negative=str(low),
                    shuffled_positive=str(plus[0][i, step] * plus[0][j, step]),
                    shuffled_negative=str(minus[0][i, step] * minus[0][j, step]),
                )
            )

    def summarize(menus):
        return {str(v): n for v, n in sorted(Counter(map(tv, menus)).items())}

    fringe = []
    for (port, step), high in plus[0].items():
        low = minus[0][port, step]
        if high != low:
            # For U(a)=exp[-ia(I-S)/2], the probability of seeing a changed
            # stock is 2 P(odd) sin²(a/2). Fringes include the dark branch.
            sample = (Q(0), Q(1, 4), Q(3, 4), Q(1), Q(0))
            fringe.append(
                dict(
                    port=port,
                    after_services=step,
                    positive_odd=str(high),
                    negative_odd=str(low),
                    positive_fringe=[str(2 * high * v) for v in sample],
                    negative_fringe=[str(2 * low * v) for v in sample],
                )
            )
    # In a Euclidean chart, the polarization identity fixes the Gram matrix
    # of three unit vectors from the station-to-station distances.
    tripod = None
    for home in sorted(ball):
        for points in combinations(sorted(at(home).keys() & ball), 3):
            if all(y not in at(x) for x, y in combinations(points, 2)):
                tripod = dict(
                    home=home,
                    neighbours=points,
                    distances=[2, 2, 2],
                    squared_norm_of_three_unit_vectors_sum=-3,
                )
                break
        if tripod:
            break
    return dict(
        edges=edges,
        schedule=schedule,
        single_port_TV=summarize(singles),
        resolving_single_ports=[i for (i,) in singles if tv((i,))],
        dual_port_TV=summarize(pairs),
        all_ports_TV=str(tv(menus[-1])),
        resolving_pairs=[
            dict(ports=list(pair), TV=str(tv(pair))) for pair in pairs if tv(pair)
        ],
        disjoint_clock_pairs=len(disjoint),
        compared_service_stops=8,
        max_individual_odd_contrast=str(
            max(abs(x - minus[0][k]) for k, x in plus[0].items())
        ),
        nonzero_clock_coincidences=probes,
        clock_actions_over_pi=["0", "1/3", "2/3", "1", "2"],
        unequal_fringe=fringe,
        seam_capacity_difference_in_bits=[
            str(sum(2 * (plus[0][i, k] - minus[0][i, k]) for i in range(len(edges))))
            for k in range(8)
        ],
        log_orbit_difference_by_log_prime=[
            {str(prime): str(v) for prime, v in sorted(row.items()) if v}
            for row in orbit_slope
        ],
        integer_hop_tripod=tripod,
    )


def run(archive):
    small = json.loads((HERE / "native-balls.json").read_bytes())
    source = json.loads((HERE / "comparisons.json").read_bytes())[
        "paired_guard_preparation"
    ]
    a, b = [evaluate(archive, cut, source, small) for cut in (3000, 7904)]
    if a != b:
        raise ValueError("Release cuts disagree")
    return dict(manifests=sphere.MANIFESTS, **a)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=sphere.DEFAULT)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = json.dumps(run(args.archive), indent=2) + "\n"
    if args.verify:
        if result != (HERE / "boundary-readers.json").read_text():
            raise SystemExit("The boundary comparison changed")
        print(
            "Verified every single port, port pair and disjoint exchange probe at both cuts."
        )
    else:
        print(result, end="")
