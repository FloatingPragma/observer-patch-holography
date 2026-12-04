import unittest
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product

from model.executable_model.carrier import CELL_SEAMS
from model.candidate_laws.reciprocal_seam.openwave.row_13 import tagged_composites as experiment


class ThreeTaggedQuarks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = experiment.report()

    def test_six_colour_tensor_from_four_levi_civita_symbols(self):
        colours = (1, 2, 3)
        epsilon = {p: (-1) ** sum(a > b for a, b in combinations(p, 2)) for p in permutations(colours)}
        actual = experiment.singlet(experiment.PAIRS)
        for word in product(colours, repeat=6):
            amp = sum(
                sign
                * epsilon.get((a, *word[0:2]), 0)
                * epsilon.get((b, *word[2:4]), 0)
                * epsilon.get((c, *word[4:6]), 0)
                for (a, b, c), sign in epsilon.items()
            )
            ports = [0] * 11
            for slot, colour in zip((0, 1, 5, 9, 7, 10), word, strict=True):
                ports[slot] = colour
            self.assertEqual(actual.get(tuple(ports), 0), -amp)
        counts = Counter(
            (r["original_pairs"], r["joint_antisymmetric_probability"])
            for r in self.data["singlet_pairing_reads"]
        )
        self.assertEqual(counts, {(3, "1"): 1, (1, "0"): 6, (0, "1/4"): 8})

    def test_occupied_cut_floor_on_each_possible_fragment_size(self):
        adjacent = [sum(1 << (b if a == i else a) for a, b in CELL_SEAMS if i in (a, b)) for i in range(12)]
        cuts = [
            min(
                sum((neighbors & ~mask).bit_count() for i, neighbors in enumerate(adjacent) if mask >> i & 1)
                for mask in range(1 << 12)
                if mask.bit_count() == k
            )
            for k in range(9)
        ]
        self.assertEqual(cuts, self.data["single_cell_boundary_floors_0_to_8"])
        self.assertTrue(all(cuts[i + j] <= cuts[i] + cuts[j] for i in range(9) for j in range(9 - i)))
        for n, key, count, minimum in ((7, "uud", 14, 120), (8, "udd", 21, 128)):
            rows = self.data[key]["all_fragment_partitions"]
            parts = {tuple(r["fragment_sizes"]): r["floor"] for r in rows}
            self.assertEqual(len(parts), count)
            self.assertTrue(all(sum(p) == n and v == 8 * sum(cuts[k] for k in p) for p, v in parts.items()))
            self.assertEqual(min(parts.values()), minimum)

    def test_meter_from_incident_local_swap_comparisons(self):
        sites = {s for pair in experiment.PAIRS for s in pair}
        for key, weak in (("uud", {11}), ("udd", {11, 4})):
            case = self.data[key]
            where = sites | weak
            boundary = sum((a in where) != (b in where) for a, b in CELL_SEAMS)
            inside = [p for p in CELL_SEAMS if set(p) <= where]
            # A native pair is odd with certainty; a cross-tag or weak/colour
            # exchange has zero expectation. Two identical weak labels are even.
            odd = sum(1 if p in experiment.PAIRS else Fraction(1, 2) for p in inside if not set(p) <= weak)
            self.assertEqual(Fraction(case["source_mean"]), Fraction(17 * boundary, 2) + odd)
            self.assertEqual(
                Fraction(case["all_red_mean"]),
                Fraction(17 * boundary + sum(len(set(p) & weak) == 1 for p in inside), 2),
            )
            self.assertEqual(
                Fraction(case["all_home_gateways_open_variance"]) - Fraction(case["source_variance"]),
                Fraction(1, 4),
            )
        self.assertEqual(
            self.data["exterior_contact"], {"home_port": 0, "peer_owner": 48006719, "peer_port": 3}
        )

    def test_strict_upper_tail_uses_the_dressed_operator(self):
        # A separate charged-source expansion stores the literal stock tuple and
        # sparse signed link list. It sums the odd projector even on identical inputs.
        _, edges, _ = experiment.chamber()
        charges = experiment.CHARGE_THIRDS
        state = {}
        for port_word, amp in experiment.singlet(experiment.PAIRS).items():
            stocks = [0] * 36
            stocks[12 : 12 + len(port_word)] = port_word
            stocks[23] = 5
            state[tuple(stocks), ()] = amp
        source_norm = sum(a * a for a in state.values())

        def action(state):
            out = Counter()
            for (stocks, field), amp in state.items():
                for i, (a, b) in enumerate(edges):
                    left, right = stocks[a], stocks[b]
                    out[stocks, field] += (1 + 16 * (bool(left) != bool(right))) * amp
                    if left == right:
                        out[stocks, field] -= amp
                        continue
                    moved = list(stocks)
                    moved[a], moved[b] = right, left
                    written = dict(field)
                    written[i] = written.get(i, 0) + charges[right] - charges[left]
                    if not written[i]:
                        del written[i]
                    out[tuple(moved), tuple(sorted(written.items()))] -= amp
            return {k: a for k, a in out.items() if a}

        for root in (202, 220):
            after = action(state)
            for k, a in state.items():
                after[k] = after.get(k, 0) - root * a
            state = {k: a for k, a in after.items() if a}
        norm = sum(a * a for a in state.values())
        twice_h_state = action(state)
        measured = Fraction(sum(a * twice_h_state.get(k, 0) for k, a in state.items()), 2 * norm)
        self.assertEqual(Fraction(norm, source_norm), 25826)
        self.assertEqual(measured, Fraction(1739121, 12913))
        for name, rayleigh in (("uud", measured), ("udd", Fraction(7181274835, 54408626))):
            case = self.data[name]
            row = case["above_breakup_witness"]
            low = Fraction(row["strictly_above_breakup_weight_at_least"])
            self.assertEqual(Fraction(row["polynomial_rayleigh_quotient"]), rayleigh)
            self.assertGreater(rayleigh, case["disconnected_or_independent_floor"])
            self.assertGreater(low, 0)
            self.assertLess(low + Fraction(case["subthreshold_spectral_weight_at_least"]), 1)
