"""Independent instrument, multiple-marker and held receiver checks."""
from collections import defaultdict
from pathlib import Path
import json

import numpy as np

from ...observer_metrology.charge.balance import impulse_law
from ..comparison_green.instrument import SWAP
from .__main__ import EDGES, N, PORTS, averaged, embed, mark, source_impulse_distribution, sources, transition


def test_archive_rays_give_the_electrical_unit_on_an_actual_rotor():
    cases,_ = sources()
    for case in cases.values():
        p,n = source_impulse_distribution(case)
        w = [mark(s) for s in case["word"]][:n]
        h = [mark(s) for s in case["host"]]
        oracle = impulse_law(w,h,"distributed")
        assert abs(sum(p.values())-1)<1e-14
        assert all(abs(p[k]-oracle.get(k,0))<1e-13 for k in p)
        # An internal change of polarization cannot change the controlled mark action.
        for s in case["word"]:
            v = embed(*s)
            assert abs(np.vdot(v,v)-1)<1e-14


def test_many_marker_marginals_and_full_swap_including_archive_polarizations():
    cases,_ = sources()
    for s in cases["marked"]["word"]+cases["clear"]["word"]:
        for t in cases["neutral_100"]["host"]:
            psi = np.kron(embed(*s),embed(*t))
            sym = (psi+SWAP@psi)/2
            anti = (psi-SWAP@psi)/2
            # Read both outgoing sector marginals from the unnormalized sign branches.
            reduced = np.outer(sym,sym.conj())+np.outer(anti,anti.conj())
            diagonal = reduced.diagonal().real.reshape(6,6)
            expected = (s[0]+t[0])/2
            assert abs(diagonal[3:,:].sum()-expected)<1e-13
            assert abs(diagonal[:,3:].sum()-expected)<1e-13
    for complement in (False,True):
        initial = tuple(int((i in (0,3))!=complement) for i in range(12))
        ensemble = {initial:1.}
        for _ in range(4):
            fresh = defaultdict(float)
            for occ, value in ensemble.items():
                for i,j in EDGES:
                    swapped = list(occ)
                    swapped[i],swapped[j] = swapped[j],swapped[i]
                    fresh[occ] += value/(2*len(EDGES))
                    fresh[tuple(swapped)] += value/(2*len(EDGES))
            ensemble = fresh
        observed = sum(value*np.array(occ) for occ,value in ensemble.items())
        np.testing.assert_allclose(observed, np.linalg.matrix_power(transition("retained"),4)@initial)
    np.testing.assert_allclose(transition("delivered"),np.eye(12),atol=2e-14)
    shape = (averaged("retained")[:,0]-averaged("retained")[:,3])*512/60
    np.testing.assert_allclose(shape[list(PORTS)],[.25,.05,-.05,-.25],atol=1e-12)


def test_blind_counts_link_charge_and_separate_the_two_decisive_controls():
    data = json.loads(Path(__file__).with_name("results.json").read_text())
    exact = {"marked":2/3,"clear":-1/3,"neutral_100":0,"positive_011":1,
             "conjugate_100":-1,"inactive_source":0}
    for lab in data["labs"]:
        cases = lab["cases"]
        for name,q in exact.items():
            addressed = cases[name]
            assert addressed["source"]["in_unit"][1]<=q<=addressed["source"]["in_unit"][2]
            for arm,truth in (("retained",q/10),("delivered",0)):
                for triple in addressed[arm]["link"].values():
                    assert triple[1]<=truth<=triple[2]
                for p in addressed[arm]["ports"].values():
                    for read in p["direct_and_reversed"]:
                        assert np.sum(read["clock_by_rotor"])==N
                        assert all(sum(bank["draws"])==N for bank in read["work_clock"].values())
            for interval in addressed["retained"]["residual"].values():
                assert interval[1]<=0<=interval[2]
        for k in ("clock","mechanical"):
            odd = cases["neutral_reference_unwired"]["retained"]["link"][k]
            same_signal = cases["neutral_word_against_empty_host_unwired"]["retained"]["link"][k]
            assert odd[1]>.09 and max(odd[1],same_signal[1])<min(odd[2],same_signal[2])
            assert cases["inactive_emission"]["retained"]["link"][k][1] <= 0
        cut = cases["positive_011"]["far_force_cut"]["link"]
        assert cut["mechanical"]==[0,0,0] and cut["clock"][1]>.09
    for board in data["uniform_sink_transfer_from_held_boards"].values():
        assert board["adapted_charged_prediction"]["positive_011"][1]<0
        assert board["adapted_charged_prediction"]["clear"][0]>0

