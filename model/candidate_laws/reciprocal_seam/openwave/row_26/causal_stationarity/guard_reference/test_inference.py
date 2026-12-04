"""Compare inference with forward evolution of every sharp preparation on short calendars."""

from itertools import product
from math import prod
import random
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_26.causal_stationarity.guard_reference.inference import (
    measure,
)


def forward_law(calendar, births, observations, prior):
    owners = sorted({site for pair in calendar for site in pair})
    weights = [0] * (2**len(births))
    for initial in product(range(3), repeat=len(owners)):
        loads = dict(zip(owners, initial))
        signs = {}
        for i, (a, b) in enumerate(calendar):
            if {loads[a], loads[b]} == {0, 2}:
                signs[i] = int(loads[a] == 2)
                loads[a] = loads[b] = 1
        if not all((i in signs) == value for i, value in observations.items()):
            continue
        if any(i not in signs for i in births):
            continue
        position = 0
        for i in births:
            position = 2*position + signs[i]
        weights[position] += prod(prior[v] for v in initial)
    return {"weights": weights, "denominator": sum(prior)**len(owners)}


class InferenceTests(unittest.TestCase):
    def test_short_calendars_match_complete_enumeration(self):
        rng = random.Random(394867)
        priors = [(1, 5, 1), (3, 0, 1), (0, 3, 2), (5, 1, 4), (0, 1, 0)]
        for _ in range(160):
            sites = range(rng.randrange(2, 7))
            calendar = [tuple(rng.sample(sites, 2)) for _ in range(rng.randrange(1, 9))]
            indices = list(range(len(calendar)))
            births = rng.sample(indices, rng.randint(0, min(len(indices), 3)))
            observations = {i: rng.choice((False, True)) for i in indices if rng.randrange(4) == 0}
            prior = rng.choice(priors)
            with self.subTest(calendar=calendar, births=births, observations=observations, prior=prior):
                self.assertEqual(measure(calendar, births, observations, prior=prior),
                                 forward_law(calendar, births, observations, prior))

    def test_unread_service_is_sum_of_both_local_outcomes(self):
        calendar = [(2, 3), (1, 2), (0, 1)]
        whole = measure(calendar, [2])
        quiet = measure(calendar, [2], {0: False})
        strict = measure(calendar, [2], {0: True})
        self.assertTrue(all(strict["weights"]))
        self.assertTrue(all(quiet["weights"]))
        self.assertEqual(whole["weights"], [a+b for a, b in zip(quiet["weights"], strict["weights"])])
        self.assertEqual(whole["denominator"], 7**4)

    def test_reordered_births_and_reoriented_appointments(self):
        calendar = [(0, 1), (2, 3), (4, 3), (2, 1), (4, 0)]
        prior = (2, 3, 7)
        first = measure(calendar, [0, 2], prior=prior)["weights"]
        second = measure(calendar, [2, 0], prior=prior)["weights"]
        self.assertNotEqual(first[1], first[2])
        self.assertEqual(second, [first[0], first[2], first[1], first[3]])
        flipped = [(1, 0), *calendar[1:]]
        self.assertEqual(measure(flipped, [0, 2], prior=prior)["weights"], first[2:] + first[:2])

    def test_impossible_and_vacuous_observations(self):
        calendar = [(0, 1), (0, 1), (1, 2)]
        self.assertEqual(measure(calendar, [0, 1]), {"weights": [0]*4, "denominator": 343})
        self.assertEqual(measure(calendar, [0], {0: False})["weights"], [0, 0])
        self.assertEqual(measure(calendar, [], {1: True})["weights"], [0])
        self.assertEqual(measure(calendar, [2], prior=(0, 1, 0))["weights"], [0, 0])
        self.assertEqual(measure([], []), {"weights": [1], "denominator": 1})
        self.assertEqual(measure(calendar, [])["weights"], [343])

    def test_large_unread_and_observed_disconnected_components(self):
        calendar = [(2*i, 2*i+1) for i in range(180)]
        prior = (2, 9, 3)
        size = sum(prior)**2
        one_sign = prior[0]*prior[2]
        self.assertEqual(measure(calendar, [179], {1: False, 4: True}, prior=prior), {
            "denominator": size**180,
            "weights": [one_sign*(size-2*one_sign)*(2*one_sign)*size**177]*2,
        })

    def test_rejects_malformed_readers(self):
        for calendar, births, observations, prior in (
            ([(1, 1)], [], {}, (1, 5, 1)),
            ([(0, 1)], [0, 0], {}, (1, 5, 1)),
            ([(0, 1)], [-1], {}, (1, 5, 1)),
            ([(0, 1)], [], {1: True}, (1, 5, 1)),
            ([(0, 1)], [], {0: 1}, (1, 5, 1)),
            ([(0, 1)], [], {}, (1, -2, 1)),
            ([(0, 1)], [], {}, (0, 0, 0)),
        ):
            with self.subTest(calendar=calendar, births=births, observations=observations, prior=prior):
                with self.assertRaises(ValueError):
                    measure(calendar, births, observations, prior=prior)
