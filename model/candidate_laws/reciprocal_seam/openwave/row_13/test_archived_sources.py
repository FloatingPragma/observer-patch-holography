from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_13.archived_sources import (
    load_camera,
    matching_layer,
    report,
    sector_instrument,
)


class ArchivedSources(unittest.TestCase):
    def test_singlet_and_symmetric_projectors_on_all_words(self):
        weights, instrument = sector_instrument()
        for word in product((1, 2, 3), repeat=3):
            singlet, octets, symmetric = weights(word)
            self.assertEqual(singlet, Fraction(len(set(word)) == 3, 6))
            multiplicity = len(set(word))
            self.assertEqual(symmetric, {1: 1, 2: Fraction(1, 3), 3: Fraction(1, 6)}[multiplicity])
            self.assertEqual(singlet + octets + symmetric, 1)
        self.assertEqual(instrument["controls"]["coherent_determinant"], ["1", "0", "0"])
        self.assertEqual(instrument["controls"]["coherent_symmetric_RGB"], ["0", "0", "1"])

    def test_matching_excludes_collisions_and_accepts_a_short_cycle_bypass(self):
        # A square permits one departing corner to keep a neighbor.
        n = {i: {(i - 1) % 4, (i + 1) % 4} for i in range(4)}
        actual = set(matching_layer((0, 1, 2), n))
        expected = set()
        for k in range(3):
            for m in combinations(((0, 1), (1, 2), (2, 3), (3, 0)), k):
                if len({v for edge in m for v in edge}) == 2 * k:
                    permutation = dict(m) | {b: a for a, b in m}
                    expected.add(tuple(permutation.get(p, p) for p in (0, 1, 2)))
        self.assertEqual(actual, expected)
        self.assertIn((3, 1, 2), actual)

    def test_source_denominators_and_native_permutation(self):
        records = report()
        rows = load_camera()
        self.assertEqual(sum(records["wedge_selection"].values()), 3 * len(rows))
        self.assertEqual(len(records["wedges"]), 147)
        self.assertEqual(records["basis_distinct_labels"], {"1": 19, "2": 92, "3": 36})
        # Reconstruct the global product of all complete disjoint transpositions
        # once, independently of the per-candidate lookup in the source verifier.
        permutation = {p: p for p in rows}
        for p, r in rows.items():
            if r.booked < 0:
                continue
            q = r.peers[r.booked]
            if q is None:
                permutation[p] = None
            elif p < q:
                permutation[p], permutation[q] = q, p
        seen = Counter()
        for wedge in records["wedges"]:
            destination = [permutation[p] for p in wedge[:3]]
            self.assertEqual(destination, wedge[6:9])
            if wedge[-1] == "connected":
                self.assertEqual(set(destination), set(wedge[:3]))
            seen[wedge[-1]] += 1
        self.assertEqual(list(sorted(seen.values())), [7, 20, 50, 70])
        ctrl = records["matching_controls"]
        self.assertEqual(sum(ctrl["matchings_by_stocks_leaving_support"].values()), 2409)
        self.assertEqual(ctrl["connected_pairs_per_stage"], [2, 1, 0, 0, 0, 2])
        sources = records["six_colour_chamber_sources"]
        groups = sources["groups"]
        addresses = [p for g in groups for p in g["colour_rows"] + g["lower_weak_rows"]]
        self.assertEqual(len(set(addresses)), 58 * 8)
        positive = []
        for g in groups:
            word = g["basis"]
            pairs = [set(word[k : k + 2]) for k in (0, 2, 4)]
            passes = sorted(map(len, pairs)) == [2, 2, 2] and all(x != y for x, y in combinations(pairs, 2))
            self.assertEqual(Fraction(g["projector_probability"]), Fraction(int(passes), 48))
            if passes:
                positive.append(g["group"])
            for arm, weak in (("uud", 1), ("udd", 2)):
                loaded = g["loading"][arm]
                bound = 6 + weak
                swaps = sum(2 * max(0, 2 * h - 1) for h in g["route_hops"][:bound])
                self.assertEqual(loaded, {"inter_owner_swaps": swaps, "loading_port_swaps": bound,
                                          "weak_stocks": weak, "chamber_charge_thirds": 6 - 3 * weak})
            for counts in g["commissioned_clicks"].values():
                self.assertEqual(sum(counts.values()), 4096)
                if not passes:
                    self.assertEqual(counts["accepted"], 0)
        self.assertEqual(positive, [13, 15, 21, 38])
