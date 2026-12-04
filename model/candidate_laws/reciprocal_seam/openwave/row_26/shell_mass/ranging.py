"""Test free material propagation as a distance reader outside the same births."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import permutations
from math import factorial, sin

import numpy as np
from scipy.linalg import expm

from ....electric import CHARGE_THIRDS, swap_term
from ..rim_capacity.acquire import KAPPA, load, require
from ..rim_capacity.marked_material import GREEN, NEUTRAL, RED

EXPOSURES = (0.25, 0.5, 1.0)
ORDER = 10


@cache
def tagged_signal(source_stock, tag, include_source_contact):
    launch = (source_stock, tag, NEUTRAL, NEUTRAL)
    words = sorted(set(permutations(launch)))
    index = {word: i for i, word in enumerate(words)}
    twice_h = np.zeros((len(words), len(words)), dtype=int)
    bonds = range(0 if include_source_contact else 1, 3)
    for word, i in index.items():
        for j in bonds:
            # On this open path the change in charge to the left determines the
            # electric pointer. Check it against the native exchange term.
            flux = sum(
                CHARGE_THIRDS[word[k]] - CHARGE_THIRDS[launch[k]] for k in range(j + 1)
            )
            term = swap_term(word[j], word[j + 1], flux)
            moved = list(word)
            moved[j : j + 2] = (term.left, term.right)
            require(
                term.amplitude == 1
                and term.flux
                == flux + CHARGE_THIRDS[moved[j]] - CHARGE_THIRDS[word[j]],
                "Tag crossed without its signed seam receipt",
            )
            twice_h[i, i] += 2 * KAPPA * (load(word[j]) - load(word[j + 1])) ** 2 + 1
            twice_h[index[tuple(moved)], i] -= 1
    require(np.array_equal(twice_h, twice_h.T), "Nonreciprocal propagation operator")
    h = twice_h / 2
    exact = twice_h.astype(object)
    start = index[launch]
    profiles, coefficients = [], []
    for receiver in (2, 3):
        score = np.array(
            [int(w[receiver] == RED) - int(w[receiver] == GREEN) for w in words]
        )
        profiles.append(
            [float(score @ abs(expm(-1j * t * h)[:, start]) ** 2) for t in EXPOSURES]
        )
        op = np.diag(score).astype(object)
        terms = []
        for n in range(ORDER + 1):
            if n % 2 == 0:
                terms.append(
                    Q((-1) ** (n // 2) * int(op[start, start]), 2**n * factorial(n))
                )
            op = exact @ op - op @ exact
        coefficients.append(terms)
    return np.array(profiles), coefficients


def qualify(paths, owners, cases, post_marginals, peers):
    reports = []
    for path in paths:
        source = path[0]
        # Commission a local two-colour hand on a separate matched trial at each receiver.
        hand_pairs = []
        for end in path[2:]:
            reserve = min(peers(end).values(), key=lambda o: (o in path, o))
            require(end in peers(reserve).values(), "Hand has no reciprocal comparison")
            hand_pairs.append([end, reserve])
        arms = {}
        for contact in (True, False):
            group = {}
            for x in (Q(6, 11), Q(25, 44)):
                probabilities = source_weights(
                    cases, x, post_marginals, owners.index(source)
                )
                series = [[Q(0) for _ in range(ORDER // 2 + 1)] for _ in range(2)]
                traces = np.zeros((2, len(EXPOSURES)))
                for stock, p in probabilities.items():
                    red, red_terms = tagged_signal(stock, RED, contact)
                    green, green_terms = tagged_signal(stock, GREEN, contact)
                    traces += float(p / 2) * (red - green)
                    for side in range(2):
                        for n, (a, b) in enumerate(
                            zip(red_terms[side], green_terms[side], strict=True)
                        ):
                            series[side][n] += p * (a - b) / 2
                group[str(x)] = dict(
                    contrasts=traces.tolist(),
                    even_coefficients=[[str(c) for c in side] for side in series],
                )
            arms["open" if contact else "parked"] = group
        comparisons = []
        for side in (0, 1):

            def terms(g, x):
                return list(map(Q, arms[g][x]["even_coefficients"][side]))

            a, b = terms("open", "6/11"), terms("open", "25/44")
            lead = next(i for i, v in enumerate(a) if v)
            require(
                lead == side + 1 and b[lead] == a[lead],
                "Missing freely moving colour mark",
            )
            require(
                terms("parked", "6/11") == terms("parked", "25/44"),
                "Parked source still visible",
            )
            difference = next((i for i, (v, w) in enumerate(zip(a, b)) if v != w), None)
            comparisons.append(
                dict(
                    leading_power=2 * lead,
                    leading_coefficient=str(a[lead]),
                    first_source_sensitive_power=None
                    if difference is None
                    else 2 * difference,
                    coefficient_change=None
                    if difference is None
                    else str(b[difference] - a[difference]),
                )
            )
        reports.append(
            dict(path=path, hand_pairs=hand_pairs, arms=arms, comparisons=comparisons)
        )
    # Two distinct equal-load colours reduce the native hand to (I-Swap)/2.
    for left, right in ((RED, GREEN), (GREEN, RED)):
        term = swap_term(left, right, 0)
        require(
            (term.left, term.right, term.flux, term.amplitude) == (right, left, 0, 1),
            "Invalid hand",
        )
    return dict(
        hand_exposures=list(EXPOSURES),
        hand_swap_probabilities=[sin(t / 2) ** 2 for t in EXPOSURES],
        maximum_taylor_order=ORDER,
        paths=reports,
    )


def source_weights(cases, x, post_marginals, slot):
    """Post-birth sharp source labels retained on the ordinary or held mixture."""
    result = Counter()
    for case, marginals in zip(cases, post_marginals, strict=True):
        weight = case["weight"] * (x / 72 if case["agreement"] else (1 - x) / 60)
        for stock, p in marginals[slot].items():
            result[stock] += p * weight
    require(sum(result.values()) == 1, "Held colour input is not normalized")
    return result
