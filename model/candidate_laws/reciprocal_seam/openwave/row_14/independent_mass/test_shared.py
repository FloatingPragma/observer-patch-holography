"""Controls for the two calibrated readers and the shared positive shell."""
from fractions import Fraction as F
from math import pi
import json
import unittest

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_14.independent_mass import read
from model.candidate_laws.reciprocal_seam.openwave.row_14.independent_mass.recoil import pair, box
from model.candidate_laws.reciprocal_seam.openwave.row_14.independent_mass.transfer import (
    dial, blocks, pencil)


class SharedReference(unittest.TestCase):
    def test_receipt(self):
        data = read.study()
        self.assertEqual(json.loads((read.HERE/"receipt.json").read_text()),data)
        for row in data["results"]:
            self.assertLess(row["held_squared_miss_x1e55"][1],0)
            self.assertGreater(row["relative_drift_slope_x1e30"][0],0)
            for tag in ("N","P"):
                for reading in row[tag]["readings"]:
                    bound = reading["all_wait_without_line_filter"]
                    self.assertGreater(bound["score_lower_x1e6"],7450400)
                    if tag == "N":
                        self.assertGreater(min(bound["shell_signed_margins_x1e8"]),10340)

    def test_known_shell_and_wrong_ruler(self):
        # E_N²-E_P² = 16, with common arbitrary recoil momenta and rest energies 5 and 3.
        x,y = [],[]
        for r in (F(1),F(1,2),F(1,4)):
            u,v = (16/r+r)/2, (16/r-r)/2
            self.assertEqual(u*u-25,v*v-9)
            x.append(box(u-5))
            y.append(box(v-3))
        self.assertEqual(pair(x,y),tuple(map(box,(5,3,0))))
        y[-1] += F(1,1000)
        self.assertLess(pair(x,y)[2].hi,0)

    def test_station_quadrature(self):
        for duty in (F(1),F(1,2)):
            for i in (1,2,3,4,5):
                for tag in ("U","L"):
                    trial = read.reference(F(i,2),duty)[tag]
                    diff = float(F(trial["price_left_minus_right"]))
                    h = np.array([[diff,-.5],[-.5,0]])
                    for time, observed in zip((pi/2,pi),trial["transfer_and_signed"]):
                        u = expm(-1j*time*h)
                        a,b = u@np.array([1,1])/np.sqrt(2)
                        np.testing.assert_allclose(observed,[abs(u[1,0])**2,abs(a)**2-abs(b)**2],atol=1e-14)
                    self.assertEqual(diff == 0,tag=="U" or i==3)

    def test_transfer_determinant(self):
        for p in (0,1):
            poly = pencil(blocks(p,1))
            for n in (0,2,3):
                # The scalar factor in the transfer discriminant is independent of energy.
                values = read.history(p,1,n)[0]
                t = 1-dial(n)/2
                def det(energy):
                    return sum(sum(a*(energy-24)**i for i,a in enumerate(row))*t**j
                               for j,row in enumerate(poly))
                self.assertAlmostEqual(float(det(21)/det(20)),
                                       np.prod((values-21)/(values-20)),places=12)

    def test_copied_label_and_vacancy(self):
        g = read.history(0,1,0)[1][:,0].reshape(9,3)
        q = abs(g)**2
        rho = np.einsum("gi,gj->gij",g,g.conj())
        copied = rho*np.eye(3)
        np.testing.assert_allclose(copied.diagonal(axis1=1,axis2=2),q,atol=1e-14)
        self.assertGreater(abs(rho[:,0,1]).sum(),.1)
        self.assertEqual(abs(copied[:,0,1]).sum(),0)
        self.assertEqual(read.scrambled()["triple_cut_squares_sum"],162)
