from collections import defaultdict
from fractions import Fraction
from itertools import permutations
import unittest

from model.candidate_laws.reciprocal_seam.electric import swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_22 import colour_channel as assay


class ColourChannelTest(unittest.TestCase):
    def setUp(self):
        self.chamber = assay.Chamber(assay.source())

    def full_step(self, vector):
        """Apply twice the seam meter in literal material / electric words."""
        chamber = self.chamber
        out = defaultdict(int)
        for (initial, flux), amplitude in vector.items():
            diagonal = 0
            for idx, (a, b) in enumerate(chamber.edges):
                left, right = initial[a], initial[b]
                if left == right:
                    continue
                diagonal += 1 + 2 * assay.KAPPA * ((left == 0) != (right == 0))
                change = swap_term(left, right, flux[idx])
                stocks = list(initial)
                stocks[a], stocks[b] = change.left, change.right
                # Only the three fixed positions and the two mobile species are retained.
                if (stocks[chamber.fixed] not in (1, 2, 3) or stocks[chamber.second] not in (1, 2, 3)
                        or stocks[chamber.lower] != 5 or sum(bool(x) for x in stocks[:12]) != 3):
                    continue
                field = list(flux)
                field[idx] = change.flux
                out[tuple(stocks), tuple(field)] -= amplitude
            out[initial, flux] += diagonal * amplitude
        return {word: value for word, value in out.items() if value}

    def full_moments(self, singlet):
        chamber = self.chamber
        site, upper = chamber.stage(12)
        blank = (0,) * len(chamber.edges)
        vector = {}
        if singlet:
            colours = {p: (-1)**sum(x > y for i, x in enumerate(p) for y in p[i + 1:])
                       for p in permutations((1, 2, 3))}
        else:
            # Odd in the stationary pair and orthogonal to the unique three-colour singlet.
            colours = {(1, 2, 1): 1, (2, 1, 1): -1}
        for (a, b, c), sign in colours.items():
            stock = [0] * len(chamber.neighbors)
            stock[chamber.fixed], stock[chamber.second], stock[chamber.lower] = a, b, 5
            stock[site], stock[upper] = c, 4
            vector[tuple(stock), blank] = sign
        norm = len(vector)
        moments = []
        for d in range(3):
            after = self.full_step(vector)
            moments.append(Fraction(sum(v * v for v in vector.values()), norm * 4**d))
            moments.append(Fraction(sum(v * after.get(k, 0) for k, v in vector.items()), norm * 2 * 4**d))
            vector = after
        return moments

    def test_native_full_word_moments_include_recoupling_and_field_records(self):
        singlet, octet = self.full_moments(True), self.full_moments(False)
        differences = [a - b for a, b in zip(singlet, octet, strict=True)]
        result = self.chamber.shortest_read(self.chamber.stage(12))
        self.assertEqual(differences, [0, 0, 0, 0, 0, Fraction(3, 32)])
        self.assertEqual(differences[-1], Fraction(result["sharp_electric_contrast"]))
        self.assertEqual(Fraction(result["bare_contrast"]), Fraction(3, 16))

    def test_unread_routes_and_partial_source_preparation(self):
        chamber = self.chamber
        far = chamber.shortest_read(chamber.stage(33))
        self.assertEqual((far["return_paths"], far["terminal_material_words"]), (20, 1))
        self.assertEqual(far["return_plus_bare"], "1")
        self.assertEqual(far["return_plus_sharp_electric"], "1/20")
        self.assertEqual(far["joint_plus_odd_sector_contrast_sharp_electric"], "3/80")
        pointer = assay.far_return(chamber)["probabilities"]
        self.assertEqual(pointer["octet"]["sharp_electric_uniform"], ["19/20", "1/80", "3/80"])
        self.assertEqual(pointer["singlet"]["bare_alternating"], ["1", "0", "0"])
        for arm in pointer.values():
            self.assertEqual(arm["sharp_electric_uniform"], arm["sharp_electric_alternating"])
            for outcomes in arm.values():
                self.assertEqual(sum(map(Fraction, outcomes)), 1)
        levels = assay.tensor_lines()
        self.assertEqual(levels["octet_weights"], ["1/4", "3/4"])
        self.assertEqual(levels["bc_odd_given_singlet_octet"], ["1", "1/4"])
