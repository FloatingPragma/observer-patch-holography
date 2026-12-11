"""Independent joint-word propagation and falsification of the free-flight scale."""
import json
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import unittest

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from . import flight


class FreeFlightTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.words = json.loads((Path(__file__).parent/"words.json").read_text())
        cls.result = flight.report()

    def from_swaps(self, sector, start, end, rate):
        """Apply each actual sharp swap and look up its whole outgoing word."""
        w = self.words
        sites, edges = w["sites"], w["edges"]
        path = w["path"][start:end]
        words = w[sector]["words"][start:end]
        columns = [(tuple(word["stocks"]),tuple(map(F,word["field"]))) for word in words]
        n = len(path)
        H = [[F(0) for _ in range(n)] for _ in range(n)]
        for col,(stocks,field) in enumerate(columns):
            divergence = dict.fromkeys(sites,F(0))
            for (u,v),flux in zip(edges,field,strict=True):
                divergence[u] += flux
                divergence[v] -= flux
            self.assertEqual(list(divergence.values()),[CHARGE_THIRDS[s] for s in stocks])
            H[col][col] += sum(x*x for x in field)/36
            for u,v in zip(path,path[1:]):
                i,j = sites.index(u),sites.index(v)
                e = edges.index(sorted([u,v]))
                sign = 1 if u<v else -1
                term = swap_term(stocks[i],stocks[j],sign*field[e])
                target_labels, target_field = list(stocks),list(field)
                target_labels[i],target_labels[j] = term.left,term.right
                target_field[e] = sign*term.flux
                row = columns.index((tuple(target_labels),tuple(target_field)))
                H[col][col] += rate/2
                H[row][col] -= rate*term.amplitude/2
        # The common field energy, like the identical two contrast loads, is a phase.
        offset = sum(x*x for x in columns[0][1])/36
        for j in range(n):
            H[j][j] -= offset
        return H

    def test_exact_flight_probabilities(self):
        for sector,start,end,launch,time in flight.SETTINGS.values():
            slopes = self.result["relative_electric_energies"][sector][start:end]
            for rate in (F(1),F(1,2)):
                H = self.from_swaps(sector,start,end,rate)
                t = F(str(flight.DWELLS[time]))
                # Taylor terms of e^{-itH} applied to a sharp charge flag, in exact rationals.
                term = [F(j==launch) for j in range(len(H))]
                real,imag = term.copy(),[F(0)]*len(H)
                for order in range(1,83):
                    term = [sum(a*b for a,b in zip(row,term,strict=True))*t/order for row in H]
                    part = imag if order%2 else real
                    sign = (1,-1,-1,1)[order%4]
                    for j,v in enumerate(term):
                        part[j] += sign*v
                norm_bound = t*max(sum(map(abs,row)) for row in H)
                self.assertLess(norm_bound,12)
                self.assertLess(2*12**83/F(factorial(83)),F(1,10**33))
                expected = [float(x*x+y*y) for x,y in zip(real,imag,strict=True)]
                point = flight.probabilities(list(map(F,slopes)),float(rate),launch,float(t))
                np.testing.assert_allclose(point,expected,rtol=0,atol=2e-13)
                if sector=="balanced":
                    self.assertAlmostEqual(expected[launch],flight.free_return(len(H),launch,float(rate*t)),places=12)

    def test_detector_and_controls(self):
        w,r = self.words,self.result
        self.assertEqual([x["write"]["amplitude_halves"]**2 for x in w["branches"]],[1]*4)
        self.assertEqual(r["relative_electric_energies"]["balanced"],["0"]*6)
        self.assertEqual(list(map(F,r["relative_electric_energies"]["wound"])),[F(j,2) for j in range(6)])
        for label,target in (("printed",1),("changed_charged_exchange",2)):
            plate = r["plates"][label]
            self.assertLess(plate["inertia"][0],target)
            self.assertGreater(plate["inertia"][1],target)
            timed = plate["random_timer_counts"]
            self.assertEqual(sum(sum(row) for block in timed.values() for row in block),flight.SHOTS)
            self.assertTrue(all(sum(row)>0 for row in timed["at_cap"]))
            for key,obs in plate["observations"].items():
                self.assertEqual(sum(obs["counts"]),flight.SHOTS)
                self.assertTrue(all(sum(row)>0 for row in obs["counts_by_birth_branch"]))
                self.assertTrue(obs["overlap_at_every_owner"],key)
            charged = plate["observations"]["electric_control"]["measured"]
            free = plate["observations"]["late"]["forecast"]
            self.assertTrue(any(x[1]<y[0] or y[1]<x[0] for x,y in zip(charged,free,strict=True)))
        self.assertLess(r["plates"]["printed"]["inertia"][1],r["plates"]["changed_charged_exchange"]["inertia"][0])
        self.assertIsNone(flight.rate_from_return(0,6,2,[.99,1.01]))

    def test_timer_spectrum_and_saturation(self):
        # A separate cosine-mode integral recovers the finite atom and its joint return.
        for size,start,rate in ((2,0,1.),(6,2,1.),(6,2,.5)):
            k = np.pi*np.arange(size)/size
            weights = (2/size)*np.cos(k*(start+.5))**2
            weights[0] /= 2
            diffs = rate*np.subtract.outer(np.cos(k),np.cos(k))
            atom = np.exp((-1+1j*diffs)*flight.CAP)
            kernel = (1-atom)/(1-1j*diffs) + atom
            expected = (weights @ kernel @ weights).real
            normal,capped = flight.randomized_laws([0]*size,rate,start)
            result = (1-flight.TAIL)*normal[start]+flight.TAIL*capped[start]
            self.assertAlmostEqual(expected,result,places=13)
            self.assertLess(abs(result-flight.averaged_return(size,start,rate)),flight.TAIL)
        self.assertGreater(flight.averaged_return(6,2,100),flight.averaged_return(6,2,10000))
        counts = {"saturated":[[0,0,0,0,0,flight.SHOTS]]}
        self.assertIsNone(flight.global_scale(counts,[1,1]))
        for row in self.result["timer"]["counts_by_arm_direction"]:
            self.assertEqual(sum(sum(block) for block in row.values()),flight.SHOTS)
        span = self.result["timer"]["mean_programmed_duration"]
        self.assertLess(span[0],1)
        self.assertGreater(span[1],1)

    def test_common_energy_unobservable(self):
        for j in (0,1,2,3,4,5):
            direct = flight.probabilities([0]*6,1,j,2.3)
            shifted = flight.probabilities([13]*6,1,j,2.3)
            np.testing.assert_allclose(direct,shifted,rtol=0,atol=2e-14)
