import json
from hashlib import sha256
from pathlib import Path
import unittest

import numpy as np
import sympy as sp

from model.candidate_laws.mamenas_visser import candidate
from model.executable_model import cell
from ..native_energy_transfer.__main__ import references
from . import verify

HERE = Path(__file__).resolve().parent


class TestPhysicalDecay(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.receipt = json.loads((HERE / "results.json").read_text())

    def test_record_and_complete_recount(self):
        verify.check(self.receipt)
        for path, digest in self.receipt["inputs_sha256"].items():
            self.assertEqual(
                sha256((HERE.parents[5] / path).read_bytes()).hexdigest(), digest, path
            )

    def test_native_source_and_sign_tagged_split(self):
        # Independently build the branch on the actual rays of the same clock.
        identity = np.eye(36)
        transposition = np.column_stack(
            [identity[:, 6 * right + left] for left in range(6) for right in range(6)]
        )
        for modes, _ in references()[0]:
            low, high = modes[:, 0], modes[:, 1]
            ge, eg = np.kron(low, high), np.kron(high, low)
            target = np.outer(ge, ge.conj())
            for sign in (1, -1):
                projection = (identity + sign * transposition) / 2
                turn = candidate.pair_kraus(
                    candidate.seam_kraus((0, 1), 0 if sign == 1 else np.sqrt(2))
                )

                def run(before):
                    vectors = [u @ (projection @ before) for u in turn]
                    return sum(np.outer(z, z.conj()) for z in vectors)

                # Read donor low and receiver high, then split these same measured endpoints.
                self.assertTrue(
                    np.allclose(target @ run(eg) @ target, target / 4, atol=1e-13)
                )
                split = (ge + sign * eg) / np.sqrt(2)
                self.assertTrue(
                    np.allclose(run(ge), np.outer(split, split.conj()) / 2, atol=1e-13)
                )
                if sign == -1:
                    np.testing.assert_allclose(run(np.kron(low, low)), 0, atol=1e-13)

    def test_rank_of_loss_on_physical_contacts(self):
        board = {tuple(sorted(edge)) for edge in cell().seams if 0 not in edge}
        route = self.receipt["receiving_route"]
        self.assertEqual(set(route), set(range(1, 12)))
        for label, data in next(iter(self.receipt["labs"].values()))["phase"].items():
            n = len(route)
            matrix = sp.eye(n)
            edges = data["physical_receiving_contacts"]
            self.assertTrue(all(tuple(sorted(edge)) in board for edge in edges))
            if label == "all_receiving_edges":
                self.assertEqual({tuple(sorted(edge)) for edge in edges}, board)
            for a, b in edges:
                perm = sp.eye(n)
                perm.row_swap(route.index(a), route.index(b))
                matrix = (
                    perm
                    if label == "whole_exchange_control"
                    else (sp.eye(n) + perm) / 2
                ) * matrix
            loss = sp.eye(n) - matrix.T * matrix
            self.assertEqual(
                loss.rank(), 0 if label == "whole_exchange_control" else n - 1
            )
            self.assertEqual(loss * sp.ones(n, 1), sp.zeros(n, 1))
            quotient = np.eye(n) - np.ones((n, n)) / n
            singular = np.linalg.norm(
                quotient @ np.asarray(matrix, dtype=float) @ quotient, 2
            )
            self.assertAlmostEqual(
                singular, data["nonconstant_largest_singular_value"], places=11
            )

    def test_non_diagonal_material_meter(self):
        # This is a physical meter control, independent of a dictionary for packaged outputs.
        # A coherent cross-sector preparation has separated Fourier momentum peaks.
        from .source import material_momentum

        e0, e1 = [pair[0][:, 1] for pair in references()[0]]
        superposed = (e0 + e1) / np.sqrt(2)
        rho = np.outer(superposed, superposed.conj())
        for home in (0, 1):
            for sign in (-1, 1):
                law = material_momentum(rho, home, sign, 0)
                expected = np.zeros(len(law))
                expected[0] = expected[(1 - 2 * home) * 3 * sign] = 0.5
                np.testing.assert_allclose(law, expected, atol=1e-12)


if __name__ == "__main__":
    unittest.main()
