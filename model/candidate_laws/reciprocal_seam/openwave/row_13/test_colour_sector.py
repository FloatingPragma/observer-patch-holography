from hashlib import sha256
import json
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_13 import colour_sector as record


RING = [(i, (i + 1) % 6) for i in range(6)]


class ColourSectorTest(unittest.TestCase):
    def test_lowest_level_is_colour_symmetric_on_a_small_ring(self):
        for counts, singlets in (((1, 1, 1), 1), ((2, 1, 0), 0)):
            with self.subTest(counts=counts):
                edges = [tuple(sorted(e)) for e in RING]
                colour_words = sorted(record.words(counts))
                occupations = [tuple(c) for c in record.combinations(range(6), 3)]
                one_colour = record.sector(occupations, edges, record.KAPPA)
                levels, vectors = record.np.linalg.eigh(one_colour)
                lowest = vectors[:, 0] * (1 if vectors[:, 0].sum() > 0 else -1)
                self.assertGreater(lowest.min(), 0)
                residual, reached = record.copied_vector_residual(
                    occupations, edges, record.KAPPA, colour_words, lowest, levels[0])
                self.assertLess(residual, 1e-9)
                self.assertEqual(reached, len(occupations) * len(colour_words))
                index, basis = record.singlet_basis(colour_words)
                self.assertEqual(basis.shape[1], singlets)
                if singlets:
                    singlet = record.np.linalg.eigvalsh(
                        record.sector(occupations, edges, record.KAPPA, colour_words, basis, index))
                    self.assertGreater(singlet[0], levels[0] + 0.1)

    def test_a_wrong_level_is_refused(self):
        edges = [tuple(sorted(e)) for e in RING]
        occupations = [tuple(c) for c in record.combinations(range(6), 3)]
        levels, vectors = record.np.linalg.eigh(record.sector(occupations, edges, record.KAPPA))
        residual, _ = record.copied_vector_residual(
            occupations, edges, record.KAPPA, sorted(record.words((1, 1, 1))), vectors[:, 0], levels[0] + 0.25)
        self.assertGreater(residual, 1e-2)

    def test_receipt_binds_its_inputs_and_the_census(self):
        receipt = json.loads(record.OUTPUT.read_text())
        self.assertEqual(receipt['input_sha256']['row_13/binding-occupations.json'],
                         sha256(record.CENSUS.read_bytes()).hexdigest())
        self.assertEqual(receipt['input_sha256']['row_12/colour_string_tests/separation-work.json'],
                         sha256(record.CHAMBER.read_bytes()).hexdigest())
        self.assertEqual(receipt['uniform_source_census'], record.one_colour_census(record.cell_edges()))
        cell = receipt['closed_cell_two_of_each_colour']
        self.assertEqual(cell['placements'], cell['placements_reached_by_seam_exchanges'])
        self.assertGreater(receipt['singlet_minus_lowest'], 4.88)


if __name__ == '__main__':
    unittest.main()
