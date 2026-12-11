"""Recompute the addressed work records and the sharp limits of their inference."""

from itertools import product
import json
from pathlib import Path
import unittest

import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing import threshold


HERE = Path(__file__).resolve().parent


class TestThreshold(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.receipt = json.loads((HERE / "threshold.json").read_bytes())

    def test_histograms_from_signed_kernel_and_changes_in_physical_registers(self):
        native = json.loads((HERE/"native.json").read_bytes())
        birth = native["birth"]
        self.assertEqual(birth["owners"], [1557806150, 1557806151])
        self.assertEqual(birth["initial_flux_thirds"], "13/17")
        # Inspect the underlying compiled signs and retained collars directly.
        columns = [(b["coin"], b["collar"], b["left"], b["right"], b["amplitude_halves"])
                   for b in birth["branches"]]
        self.assertCountEqual(columns, [(c, -2, l, r, a) for c in (0, 1)
                                        for l, r, a in ((4, 5, 1), (5, 4, -1))])
        f = sp.Rational(birth["initial_flux_thirds"])
        change = ((f-3)**2-f**2)/36
        self.assertEqual(change, sp.Rational(25, 204))
        for n, label in ((1, "one"), (2, "two_independent_replicas")):
            expected = [[str(n), str(i*change), i, str(sp.binomial(n, i)/2**n)]
                        for i in range(n+1)]
            self.assertEqual(self.receipt["sharp_records_site_field_left_lowers_probability"][label], expected)

    def test_every_path_reunion_against_the_characteristic_function(self):
        # Native signs cancel between the common forward write and its true
        # adjoint. Projecting on ready and its orthogonal complement gives a
        # complete binary return read, independent of the unitary completion.
        for n, key in ((1, "single_reunion"), (2, "two_copy_reunion")):
            for name, result in self.receipt[key].items():
                if name in ("conditional_half_turn", "conditional_quarter_turn"):
                    site, field, joint, timing = 0, 2, (2 if name=="conditional_half_turn" else 1), False
                else:
                    site, field, joint, timing = self.receipt[
                        "settings_site_field_both_quarter_turns_timing_copied"][name]
                z = sum(sp.binomial(n, i)*sp.I**(n*site+25*i*field+(joint if i==2 else 0))
                        for i in range(n+1))/2**n
                self.assertEqual(result["material_overlap_before_timing_trace"],
                                 [str(sp.re(z)), str(sp.im(z))])
                self.assertEqual(result["observed_path_coherence"],
                                 ["0", "0"] if timing else [str(sp.re(z)), str(sp.im(z))])
                for axis, visibility in (("x", sp.re(z)), ("y", sp.im(z))):
                    for port, s in (("plus", 1), ("minus", -1)):
                        bright = (1+abs(z)**2+(0 if timing else 2*s*visibility))/4
                        other = (1-abs(z)**2)/4
                        self.assertEqual(result["path_ports_blank_or_nonblank"][axis][port],
                                         [str(bright), str(other)])
        self.assertEqual(self.receipt["two_copy_reunion"]["conditional_half_turn"][
            "observed_path_coherence"], ["-1/2", "0"])
        self.assertEqual(self.receipt["joint_phase_factor_recovered_real_imag"], {
            "field_half": ["1","0"], "conditional_half_turn": ["-1","0"],
            "conditional_quarter_turn": ["0","1"]})

    def test_what_the_receiver_can_weigh_and_the_missing_calibration(self):
        entry = self.receipt["allocation"]
        M = sp.Matrix(entry["material_work_rows"])
        D, L, U, B, J = sp.symbols("D L U B J")
        terminals = M*sp.Matrix([D, L, U, B, J])
        self.assertEqual(sp.expand(2*terminals[0]-terminals[1]), J)
        reference = sp.Matrix([entry["sufficient_independent_reference_work_row"]])
        self.assertEqual(sp.expand((reference*sp.Matrix([D, L, U, B, J]))[0]-terminals[0]), L)
        self.assertEqual(M.rank(), 2)
        self.assertEqual((M.col_join(sp.eye(5)[1, :])).rank(), 3)
        # Every change of the lower can be compensated at the occupied input.
        for v in ([1, 1, 0, 0, 0], [2, 1, 1, 0, 0], [0, 1, 0, -1, 0]):
            self.assertEqual(M*sp.Matrix(v), sp.zeros(2, 1))
        for assignment in entry["compatible_energy_assignments"]:
            self.assertEqual(M*sp.Matrix(assignment), sp.Matrix([1, 2]))

    def test_nonlinear_sector_offsets_on_the_complete_two_replica_instrument(self):
        native = json.loads((HERE/"native.json").read_bytes())
        weak = native["weak_constituents"]
        self.assertEqual(weak, [0, 0, 0, 0, 1, 1, 2])
        branches = native["birth"]["branches"]
        for n in (1, 2):
            for sequence in product([native["birth"]["withheld"], *branches], repeat=n):
                out = sum(weak[b["left"]] + weak[b["right"]] for b in sequence)
                self.assertEqual(out, 2*n)
                for f in (lambda k: k, lambda k: k*(k-1)//2, lambda k: 7*k*(k-1)-3*k):
                    self.assertEqual(f(out)-f(2*n), 0)
        self.assertEqual(self.receipt["native_inventory_comparisons"], {"repair": 55, "exchange": 49})
        # A nonadditive sector shift is ruled out by a tensor-sum physical
        # energy postulate. It is not ruled out merely by the port identities.
        self.assertNotEqual(2*(1*(1-1)//2), 2*(2-1)//2)


if __name__ == "__main__":
    unittest.main()
