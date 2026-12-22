"""Portable count reader. Run directly, optionally supplying the path to a receipt."""
from pathlib import Path
import json
import math
import sys


def check(path):
    d=json.loads(path.read_bytes());N=d['originals_per_cohort'];assert N==2**21
    eps=math.sqrt(math.log(2*65536/.01)/(2*N))
    stops=(64,96,128,256)
    for station,studies in d["stations"].items():
        for name,s in studies.items():
            r=s["ready_clock"];br=s["native"]["cross_map"];pending=r["enrolled_cross"];hits=0
            if r["nine_fourier_bins"]:
                live=N
                for plus,minus in r["link_cross_signs"]:
                    assert plus+minus==live
                    live=plus
                assert sum(r["nine_fourier_bins"])==live
                assert sum(r["nine_fourier_bins"][i] for i in (0,5,7))==pending
            else:assert pending==N
            for t,bins in enumerate(r["cross_sign_exit_by_attempt_and_key"],1):
                assert sum(map(sum,bins))==pending
                add=sum(row[j] for row in bins for j,c in enumerate(br) if c["swap"])
                hits+=add;pending-=add
                if t in (1,2,4,8):
                    assert r["stops"][str(t)]["first_hits"]==hits
                    assert r["stops"][str(t)]["right_censored_originals"]==N-hits
            assert hits==sum(r["first_hits_by_key"])==s["joint_terminal"]["original_first_hits"]
            for scale,clock in ((1,"one_offer_per_tick"),(2,"two_offers_per_tick")):
                raw=s[clock];running=0
                for t in stops:
                    v=raw["stops"][str(t)];n=scale*t
                    assert sum(raw["first_hits_each_offer"][:n])==v["first_hits"]==N-v["right_censored_originals"]
                    successes=sum(sum(a[j] for j,bb in enumerate(br) if bb['swap']) for a in v["interval_cross_by_key"])
                    assert v['first_hits']-running==successes
                    running=v['first_hits']
                    assert abs(running/N-s['original_expected_CDF'][str(n)])<eps
            if name in ("closed contact","empty donor"):assert hits==0
        c=studies["coherent link"];term=c["joint_terminal"]
        n=sum(c["ready_clock"]["first_hits_by_key"])
        assert .107<n/N<.114 and term["nuclear_witness"]["lower_determinant_fidelity_99"]>.998
        assert sum(map(sum,term["nuclear_witness"]["equal_by_base_and_pair"]))==0
        for f in term["spectator_readings"]:
            assert sum(map(sum,f["counts_by_basis"]))==n
            assert sum(map(sum,f["witness"]["equal_by_base_and_pair"]))==0
        assert term["rotor_bins_by_field_orientation_parent_daughter_charged_neutral"]=={"-1":[-6,-9,3,0],"1":[6,9,-3,0]}
        back=c["returnable"]["ready_returns"][0]["nuclear_8_9"]
        assert sum(back)==n and abs(back[0]/n-.5)<.01
        em=c["downstream_neutral"]["by_actual_emitted_Fourier_key"]
        pos=em["21"]["positive_received_source_axial"]
        assert abs(pos/em["21"]["initial_received"]-.5)<.012
        assert em["00"]["positive_received_source_axial"]==em["12"]["positive_received_source_axial"]==0
        for x in em.values():assert sum(sum(map(sum,m)) for m in x["all_AB_source_receiver_level_bins"])==x["initial_received"]
        sp=c["nuclear_spin"]["sources"]
        ss=sp["actual_first_daughters"];assert ss["nonzero_M_xyz"]==[0]*3
        totals=[sum(q) for q in ss["total_M_minus3_through_plus3"]]
        upper=sum(-math.expm1(math.log(.01/65536)/n) for n in totals)/2
        assert abs(upper-ss["upper_spin_one_population_99"])<1e-10
        assert sum(sp["planted_spin_one_daughter"]["nonzero_M_xyz"])/N>.65
        target_lower = term["nuclear_witness"]["lower_determinant_fidelity_99"]
        displayed_lower = math.floor(target_lower * 1_000_000) / 1_000_000
        displayed_upper = math.ceil(upper * 1_000_000) / 1_000_000
        print(f"{station}: {n}/{N} intact-source charge exits at eight ready opportunities; "
              f"target fidelity >= {displayed_lower:.6f}; "
              f"{pos}/{em['21']['initial_received']} upper neutral transfers; spin-one <= {displayed_upper:.6f}.")
    assert set(d["stations"])=={"east","west"}


if __name__=="__main__":
    try:check(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("RESULTS.json"))
    except (AssertionError,KeyError,ValueError,IndexError) as e:
        raise SystemExit(f"material daughter count check failed: {type(e).__name__}")
