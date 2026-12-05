"""Weigh reversible vacancy preparation, release and the overlap control on the same wires."""

from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import sin

import numpy as np
from scipy.linalg import expm

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ..four_routes.guards import load
from ..signed_loop import require
from ...row_29.finite_pulse import edge
from .work import KAPPA


def seal(stocks, field, collars):
    return (
        tuple(sorted((u, s) for u, s in stocks.items() if s != 4)),
        tuple(sorted((e, f) for e, f in field.items() if f)),
        collars,
    )


def update(key, a, b, operation):
    stock_values, field_values, collars = key
    stocks, field = dict(stock_values), dict(field_values)
    seam = edge(a, b)
    sign = 1 if a < b else -1
    left, right = stocks.get(a, 4), stocks.get(b, 4)
    prior = field.get(seam, 0) * sign
    for term in operation(left, right, prior):
        mark = collars if term.collar is None else (*collars, term.collar)
        yield (
            seal(
                stocks | {a: term.left, b: term.right},
                field | {seam: sign * term.flux},
                mark,
            ),
            Q(term.amplitude),
        )


def stroke(wave, pair, operation):
    result = Counter()
    for key, amp in wave.items():
        for new, c in update(key, *pair, operation):
            result[new] += c * amp
    require(sum(x * x for x in result.values()) == 1, "Lost a coherent branch")
    return result


def exchange(a, b, f):
    return (swap_term(a, b, f),)


def opening(schedule, donors, at, signs, reservoir):
    stocks = {u: 1 for u in donors}
    stocks[reservoir] = 0
    field = Counter()
    for i, (s, (a, b)) in enumerate(
        zip(signs, [schedule[2], schedule[4]], strict=True)
    ):
        double = a if s else b
        stocks[a], stocks[b] = (6, 0) if s else (0, 6)
        previous = {double: None}
        front = [double]
        own = donors[3 * i : 3 * i + 3]
        while not all(v in previous for v in own):
            after = []
            for u in front:
                for v in sorted(at(u)):
                    if v not in previous:
                        previous[v] = u
                        after.append(v)
            require(after, "Disjoint compensation circuit")
            front = after
        for u in own:
            while u != double:
                v = previous[u]
                field[edge(u, v)] += 1 if u < v else -1
                u = v
    divergence = Counter()
    for (a, b), v in field.items():
        divergence[a] += v
        divergence[b] -= v
    require(
        all(
            divergence[u] == CHARGE_THIRDS[stocks.get(u, 4)]
            for u in stocks.keys() | divergence.keys()
        ),
        "Unbalanced field",
    )
    wave = {seal(stocks, field, ()): Q(1)}
    for pair in schedule:
        wave = stroke(wave, pair, repair_terms)
    require(
        len(wave) == 16
        and all(
            len(key[2]) == 2 and sum(s == 0 for _, s in key[0]) == 1 for key in wave
        ),
        "Expected two births and precisely one vacancy",
    )
    return wave


def energy(wave, at):
    # Parked upper singles on any other bond cost zero even at nonzero flux.
    touched = {u for stocks, _, _ in wave for u, s in stocks}
    bonds = sorted({edge(u, v) for u in touched for v in at(u)})
    budget = Counter()
    for key, amp in wave.items():
        stocks, field = dict(key[0]), dict(key[1])
        budget["electric"] += amp**2 * sum(Q(v * v, 2) for v in field.values())
        for a, b in bonds:
            s, t = stocks.get(a, 4), stocks.get(b, 4)
            budget["load"] += amp**2 * KAPPA * (load(s) - load(t)) ** 2
            ((swapped, _),) = update(key, a, b, exchange)
            budget["exchange"] += (amp**2 - amp * wave.get(swapped, 0)) / 2
    return budget


def free_release(wave, guard, at):
    neighbours = sorted(at(guard))
    sites = [guard, *neighbours]
    mixture = Counter()
    for key, amp in wave.items():
        stocks = dict(key[0])
        mixture[tuple(stocks.get(u, 4) for u in sites)] += amp**2
    # Check that tracing the remote stock, collar and pointer records leaves a
    # diagonal mixture on the star. The edges form a tree, so integrated charge
    # across each cut fixes its pointer up to its initial reference.
    remote = {}
    for stocks, field, collars in wave:
        key = (tuple((u, s) for u, s in stocks if u not in sites), field, collars)
        inside = tuple(dict(stocks).get(u, 4) for u in sites)
        require(
            remote.setdefault(key, inside) == inside,
            "Local release retains an unaccounted coherence",
        )
    t = 1 / 8
    law = np.zeros(len(sites))
    slope = np.zeros(len(sites))
    for initial, weight in mixture.items():
        words = sorted(set(permutations(initial)))
        ix = {w: i for i, w in enumerate(words)}
        H = np.zeros((len(words), len(words)))
        for j, w in enumerate(words):
            for k in range(1, len(w)):
                p = list(w)
                term = swap_term(w[0], w[k])
                p[0], p[k] = term.left, term.right
                H[j, j] += KAPPA * (load(w[0]) - load(w[k])) ** 2 + 0.5
                H[ix[tuple(p)], j] -= 0.5
        require(np.array_equal(H, H.T), "Nonreciprocal release")
        amps = expm(-1j * t * H)[:, ix[initial]]
        vals, vecs = np.linalg.eigh(H)
        held = (vecs * np.exp(-1j * t * vals)) @ vecs[ix[initial]].conj()
        require(
            max(abs(held - amps)) < 1e-12 and abs(sum(abs(amps) ** 2) - 1) < 1e-12,
            "Release solver disagreement",
        )
        rates = -1j * H @ amps
        for w, a, rate in zip(words, amps, rates, strict=True):
            law[w.index(0)] += float(weight) * abs(a) ** 2
            slope[w.index(0)] += 2 * float(weight) * (a.conjugate() * rate).real
    return dict(
        sites=sites,
        exposure=t,
        escaped_tag_initial_slope=0,
        escaped_tag_final_slope=round(float(slope[1:].sum()), 12),
        vacancy_probabilities=[round(float(x), 12) for x in law],
        ideal_swap_hand_control_probability=round(sin(t / 2) ** 2, 12),
        all_bonds_live_initial_escape_coefficient=str(Q(len(neighbours), 4)),
    )


def experiment(info, at, schedule, paths):
    roles = info["roles"]
    guard = roles[2]
    donors = info["charge_matched_reference"]["positive_charge_owners"]
    blocked = set(roles) | set(donors)
    blocked |= {v for u in list(blocked) for v in at(u)}
    eligible = set(paths) - blocked
    arms = []
    held_wave = None
    optical_pairs = {}
    for degree in (1, 2, 3):
        route = min(
            (paths[u] for u in eligible if len(at(u)) == degree),
            key=lambda p: (len(p), p),
        )
        hops = list(zip(route, route[1:]))
        tour = [*hops, *reversed(hops[:-1])]
        start = opening(schedule, donors, at, (0, 0), route[-1])
        wave = start
        before = energy(start, at)
        work = []
        for pair in tour:
            wave = stroke(wave, pair, exchange)
            this = energy(wave, at)
            work.append(sum(this.values()) - sum(before.values()))
        # Read every final native stock, pointer, amplitude and collar against
        # independent endpoint transposition, then undo the whole operation.
        expected = {}
        for (sv, fv, marks), amp in start.items():
            stocks = dict(sv)
            stocks[route[-1]], stocks[guard] = 4, 0
            expected[seal(stocks, dict(fv), marks)] = amp
        require(dict(wave) == expected, "Tour changed a spectator or a signed field")
        after = energy(wave, at)
        delta = {k: after[k] - before[k] for k in before}
        restore = wave
        for pair in reversed(tour):
            restore = stroke(restore, pair, exchange)
        require(
            restore == start
            and delta["electric"] == 0
            and sum(delta.values()) == 25 - Q(17 * degree, 2),
            "Source, preparation work or reversal differs",
        )
        arms.append(
            dict(
                reservoir=route[-1],
                reservoir_degree=degree,
                route=route,
                signed_work_by_stroke=[
                    str(b - a) for a, b in zip([Q(0), *work[:-1]], work, strict=True)
                ],
                total_work=str(work[-1]),
                energy_changes={k: str(v) for k, v in delta.items()},
                exact_inverse_restores_all_records=True,
            )
        )
        if degree == 2:
            held_wave = wave
            reserve = route[-1]
            paired_tour = tour
    control = {}
    for signs in product(range(2), repeat=2):
        wave = opening(schedule, donors, at, signs, reserve)
        budget = energy(wave, at)
        control[signs] = budget
        switched = wave
        for pair in paired_tour:
            switched = stroke(switched, pair, exchange)
        switched_budget = energy(switched, at)
        require(
            switched_budget["electric"] == budget["electric"]
            and sum(switched_budget.values()) - sum(budget.values()) == 8,
            "Closed switch differs across birth orientations",
        )
        optical_pairs[signs] = (wave, switched)
    changes = {
        key: (
            control[0, 0][key]
            + control[1, 1][key]
            - control[0, 1][key]
            - control[1, 0][key]
        )
        / 2
        for key in ("load", "exchange", "electric")
    }
    require(
        changes["load"] == changes["exchange"] == 0,
        "Sign-only material control changed",
    )
    return dict(
        reservoirs=arms,
        release=free_release(held_wave, guard, at),
        sign_only_equal_minus_opposite={k: str(v) for k, v in changes.items()},
        sign_only_per_orientation={
            str(k): {i: str(j) for i, j in v.items()} for k, v in control.items()
        },
    ), optical_pairs
