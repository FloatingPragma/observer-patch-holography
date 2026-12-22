"""Rebuild all original-start material-daughter, clocks and terminal readings."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from . import apparatus as a
from . import detectors,timing,spin

HERE=Path(__file__).resolve().parent


def source_audit():
    ideal=(np.diag([1.,-1.,-1.]),np.diag([-1.,1.,-1.]))
    _,maps,_=a.bell(ideal)
    for (k,l),v in maps.items():
        expected=np.diag(np.exp(-2j*np.pi*(k+l)*np.arange(3)/3))/(3*math.sqrt(3))
        np.testing.assert_allclose(v,expected,atol=2e-14)
    tests=0
    for x in range(3):
        for y in range(3):
            e=np.outer(a.I[x],a.I[y])
            terms=[m@e@m.conj().T for (k,l),m in maps.items() if (k+l)%3==0]
            np.testing.assert_allclose(sum(terms),e/9,atol=1e-14)
            tests+=1
    for ab in (1,-1):
        assert max(0,(-1)+(-1)-2*ab)==0
    return {"matrix_units_of_the_unknown_logical_input":tests,"independent_mask_keys":a.twirl_check(),
            "ideal_retained_fourier_maps":3,"incoming_single_sharp_self_minus":"1/3",
            "simultaneous_self_ready":"1/9"}


def run(mutate=False):
    out={"schema":"oph.mv.open_material_daughter.v1","originals_per_cohort":a.SHOTS,
         "postings_per_contrast_bank":a.POST,"calibration_shots":a.CAL_SHOTS,"geometry":a.geometry(),
         "operator_tests":source_audit(),"raw_stops":list(timing.RAW_STOPS),
         "ready_stops":list(timing.READY_STOPS),"fourier_bins":list(timing.FOURIER_KEYS),
         "four_basis_tag_order":["".join(map(str,k)) for k in detectors.DIGITS],
         "self_order":["++","+-","-+","--"],"confidence":{"family_cells":detectors.FAMILY,
         "family_error":.01},"stations":{}}
    for station in a.STATIONS:
        studies={};out["stations"][station]=studies
        for condition in timing.CONDITIONS:
            actual="parked pulse" if mutate and condition=="coherent link" else condition
            native=a.material(station,actual);rec,_,weights,_,gap=native
            # The outgoing analyser aligns the actual native turn axis with the Fourier chart.
            s=rec["calibration"]["outgoing_clock_posted_s"]
            rotation=a.spin((19,20),s)
            axis=Rotation.from_matrix(rotation).as_rotvec()
            angle=np.linalg.norm(axis);axis/=angle
            align,_=Rotation.align_vectors([np.ones(3)/np.sqrt(3)],[axis])
            np.testing.assert_allclose(align.as_matrix()@rotation@align.as_matrix().T,
                  Rotation.from_rotvec(np.ones(3)*gap/np.sqrt(3)).as_matrix(),atol=2e-12)
            expected=timing.expected(512,condition,weights)
            ready=timing.ready_cohort(station,condition,native)
            studies[condition]={"native":rec,"ready_clock":ready,
                 "original_expected_CDF":{str(j):a.rd(expected[j]) for j in sorted({s*k for s in timing.RAW_STOPS for k in (1,2)})},
                 "one_offer_per_tick":timing.raw_cohort(station,condition,native,1),
                 "two_offers_per_tick":timing.raw_cohort(station,condition,native,2),
                 "joint_terminal":detectors.material_read(station,condition,ready,native)}
            if condition=="coherent link":
                studies[condition]["returnable"]=timing.recapture(station,ready)
                independent=timing.ready_cohort(station,condition,native,"new cohort for outgoing upper receiver")
                studies[condition]["downstream_neutral"]=detectors.downstream(station,independent)
                spin_source=timing.ready_cohort(station,condition,native,"independent spin-coincidence source")
                studies[condition]["nuclear_spin"]=spin.acquire(station,spin_source,native[3])
    return out


def certify(result):
    n=result["originals_per_cohort"];tol=math.sqrt(math.log(2*detectors.FAMILY/.01)/(2*n))
    for studies in result["stations"].values():
        for name,s in studies.items():
            for clock in ("one_offer_per_tick","two_offers_per_tick"):
                total=0;period=s[clock]
                for stop in period["stops"].values():
                    raw=stop["raw_appointments"];total=sum(period["first_hits_each_offer"][:raw])
                    assert total==stop["first_hits"]==n-stop["right_censored_originals"]
                    p=s["original_expected_CDF"][str(raw)];assert abs(total/n-p)<tol
            if name=="coherent link":
                assert s["joint_terminal"]["nuclear_witness"]["lower_determinant_fidelity_99"]>.98
                assert all(f["witness"]["lower_determinant_fidelity_99"]>.98 for f in s["joint_terminal"]["spectator_readings"])
                measured=s["nuclear_spin"]["sources"]
                assert measured["actual_first_daughters"]["upper_spin_one_population_99"]<.001
                assert sum(measured["planted_spin_one_daughter"]["nonzero_M_xyz"])/n>.65
                for key,v in s["downstream_neutral"]["by_actual_emitted_Fourier_key"].items():
                    target=.5 if key=="21" else 0.
                    assert abs(v["positive_received_source_axial"]/v["initial_received"]-target)<.02
            if name in ("bare donor","dephased link"):
                assert s["joint_terminal"]["nuclear_witness"]["lower_determinant_fidelity_99"]<1/3
            if name in ("closed contact","empty donor"):assert s["joint_terminal"]["original_first_hits"]==0


def main():
    ps=argparse.ArgumentParser();g=ps.add_mutually_exclusive_group()
    g.add_argument("--write",action="store_true");g.add_argument("--mutate",action="store_true")
    args=ps.parse_args()
    result=run(args.mutate)
    try:certify(result)
    except AssertionError:
        raise SystemExit("material daughter rejected by the native clock, constituent, or outgoing-receiver gate")
    path=HERE/"RESULTS.json"
    data=(json.dumps(result,sort_keys=True,separators=(',',':'))+'\n').encode()
    if args.write:path.write_bytes(data)
    elif data!=path.read_bytes():raise SystemExit("original-start material daughter receipt differs")
    print("material daughter receipt",hashlib.sha256(data).hexdigest())


if __name__=="__main__":main()
