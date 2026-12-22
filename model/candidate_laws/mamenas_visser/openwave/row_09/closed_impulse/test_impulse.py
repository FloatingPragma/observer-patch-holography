"""Independent group, source/sign, crossing, and half-flux checks."""

import json
import math
from pathlib import Path
import unittest

import numpy as np

from . import instrument as ex
from . import twist

HERE = Path(__file__).resolve().parent


class ImpulseTests(unittest.TestCase):
    def test_balanced_plate_on_all_initial_momentum_pairs(self):
        n=8
        F=np.column_stack([np.exp(2j*math.pi*k*np.arange(n)/n)/math.sqrt(n) for k in range(n)])
        joints=np.kron(F,F)
        x,y=np.indices((n,n))
        for a in (-1,0,1):
            unit=np.exp(2j*math.pi*a*(x-y)/n).ravel()
            expected=np.zeros((n*n,n*n))
            for j in range(n):
                for k in range(n):
                    expected[((j+a)%n)*n+(k-a)%n,j*n+k]=1.
            np.testing.assert_allclose(joints.conj().T@(unit[:,None]*joints),expected,atol=2e-14)
            _,_,_,res=ex.plate(n,a)
            self.assertLess(res,1e-12)
            if a:
                self.assertGreater(ex.plate(n,a,False)[3],.7)

    def test_terminal_stocks_and_all_origin_records(self):
        results=json.loads((HERE/"results.json").read_bytes())
        for lab in results["labs"]:
            for arm,raw in lab["source_sign_donor_receiver_counts_2_4_4"].items():
                tensor=np.asarray(raw).reshape(2,4,4)
                self.assertEqual(tensor.sum(),2**36)
                if arm=="hot":self.assertTrue(np.all(tensor[:,1,2]>0))
                else:self.assertTrue(np.all(tensor[:,1,2]==0))
            for row in lab["support_and_payload"]:
                self.assertEqual(sum(row["draws"]),2**36)
                self.assertEqual(row["draws"][3]+row["draws"][7],0)
                total=sum(row["target_bins"])%row["N"]
                self.assertEqual(total,0 if row["support_on"] else row["impulse"]%row["N"])
            for row in lab["last_crossings"]:
                self.assertEqual(sum(row["draws"]),2**36)
                self.assertEqual(len(row["labels"]),len(row["draws"]))
                for band,record in row["direction"].items():
                    independent=[sum(v for name,v in zip(row["labels"],row["draws"],strict=True)
                                     if name.split("/")[1:]==[band,f"step{d}"]) for d in (-1,0,1)]
                    self.assertEqual(independent,record["crossings"])
                    if row["guide"]=="disconnected":
                        self.assertEqual(independent[0]+independent[2],0)

    def test_mechanical_response_and_unsorted_transient(self):
        results=json.loads((HERE/"results.json").read_bytes())
        gamma=results["standing_gamma"]
        for lab in results["labs"]:
            for row in lab["last_crossings"]:
                q=2*math.pi*row["kick"]/row["N"]
                data=row["direction"]
                if row["guide"]!="active":
                    continue
                if row["frequency_sort"] and q:
                    dv=math.cos(gamma)*math.sin(q)/math.sqrt(
                        1-math.cos(gamma)**2*math.cos(q)**2)
                    for key,v in (("upper",dv),("lower",-dv)):
                        self.assertAlmostEqual(data[key]["predicted_velocity"],v,places=11)
                        self.assertLessEqual(data[key]["interval"][0],v)
                        self.assertLessEqual(v,data[key]["interval"][1])
                    lo,hi=data["upper"]["finite_inertial_coefficient_interval"]
                    self.assertLess(lo,math.tan(gamma));self.assertLess(math.tan(gamma),hi)
                if not row["frequency_sort"] and row["stop"]<=2:
                    predicted=0 if row["stop"]==1 else math.sin(2*q)*math.sin(2*gamma)
                    self.assertAlmostEqual(data["unread"]["predicted_velocity"],predicted,places=11)

    def test_twisted_dense_operator_and_independent_count_decode(self):
        result=json.loads((HERE/"twist.json").read_bytes());n=result["enrolled_sites"]
        _,coin,_,_=ex.apparatus(2,"active")
        for phi in (0.,math.pi,-math.pi):
            diag=np.diag([np.exp(-1j*phi/n),np.exp(1j*phi/n)])@coin
            freq=min(z for z in -np.angle(np.linalg.eigvals(diag)) if z>0)
            _,_,z,_=twist.field(phi,"wrap",True)
            self.assertAlmostEqual(-np.angle(z),freq,places=12)
        for lab in result["labs"]:
            for arm,studies in lab["studies"].items():
                for key,r in studies.items():
                    for bank in (r["X"],r["Y"]):
                        ds=bank["draws"];self.assertEqual(sum(ds),2**42)
                        plus=sum(v for k,v in zip(bank["labels"],ds,strict=True) if k.endswith("/plus"))
                        minus=sum(v for k,v in zip(bank["labels"],ds,strict=True) if k.endswith("/minus"))
                        self.assertAlmostEqual((plus-minus)/(plus+minus)*17/8,
                                               bank["estimated_component"],places=11)
                    if arm.startswith("native") and key!="0":
                        a,b=r["difference_from_zero_flux"]
                        self.assertLess(a,result["bare_difference"]);self.assertLess(result["bare_difference"],b)
                        self.assertLess(b,result["alternative_difference"])
                    if arm.startswith("planted") and key!="0":
                        a,b=r["difference_from_zero_flux"]
                        self.assertLess(a,result["alternative_difference"])
                        self.assertLess(result["alternative_difference"],b)
                        self.assertLess(result["bare_difference"],a)
