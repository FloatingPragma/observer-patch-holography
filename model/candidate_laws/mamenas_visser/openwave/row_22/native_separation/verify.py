"""Standalone standard-library decoder for the two complete cold-store records."""
import argparse
import hashlib
import json
import math
from pathlib import Path

HERE=Path(__file__).resolve().parent


def outputs(rung,cut):
    if not rung:
        return [(0,0,0,1.)]
    return [(sign,donor,0 if cut else store,.25)
            for sign in (0,1) for donor,store in [(rung,0),(0,rung)]]


def single_pair(q,cut):
    p=[0.]*324
    for i in range(3):
        for j in range(3):
            for a,d,s,p1 in outputs(i,cut):
                for b,e,t,p2 in outputs(j,cut):
                    k=((a*3+d)*3+s)*18+(b*3+e)*3+t
                    p[k]+=q[3*i+j]*p1*p2
    return p


def check(receipt,mutate=False):
    root=HERE.parents[5]
    for path,expected in receipt["inputs_sha256"].items():
        assert hashlib.sha256((root/path).read_bytes()).hexdigest()==expected,path
    eps=receipt["bin_probability_radius_99"]
    n=receipt["counts_per_bank"]
    assert receipt["move_channel"]["matrix_unit_output_checks"]==144*receipt["move_channel"]["oriented_port_labels"]
    assert receipt["move_channel"]["max_error"]<1e-13
    for group in receipt["all_two_site_effects"].values():
        assert all(group[x]==0 for x in ("other/other","A/other","other/B"))
        assert group["A/B"]>0
    observations=0
    for b in receipt["boards"].values():
        assert b["outside_adjacent_pair_count"]==b["ports"]*(b["ports"]-1)//2-b["edges"]
        for lab in b["labs"]:
            for d,route in lab["routes"].items():
                assert len(route["route"])-1==int(d)
                for attempts in route["aa_bb_ab_active_moved_per_offer"]:
                    assert len(attempts)<=20
                    assert all(row[4]==0 for row in attempts[:-1])
                    assert all(row[3]==int(row[0]+row[1]-2*row[2]>0) for row in attempts)
            for radius,panel in lab["static_plates"].items():
                d=int(radius)
                for name,a in panel["arms"].items():
                    p=single_pair(a["initial_level_probs"],name.endswith("cut"))
                    assert max(abs(x-y) for x,y in zip(p,a["all_final_computed"],strict=True))<3e-12
                    assert sum(a["all_final_counts"])==sum(a["initial_level_counts"])==n
                    assert max(abs(c/n-pi) for c,pi in zip(a["all_final_counts"],p,strict=True))<eps
                    sum_energy=store_energy=0.
                    for i,pi in enumerate(p):
                        k,j=divmod(i,18)
                        sd,ss=divmod(k%9,3);td,ts=divmod(j%9,3)
                        sum_energy+=pi*(sd+ss+td+ts)
                        store_energy+=pi*(ss+ts)
                    if not name.endswith("cut"):
                        assert abs(sum_energy-2)<1e-10 and abs(store_energy-1)<1e-10
                        native=sum_energy-2+(d if mutate else 0)
                        assert abs(native)<1e-10,"charged link debit inserted into native output"
                    else: assert store_energy==0
                    observations+=1
                lp=panel["excited_link_sign_donor_store_probabilities"]
                assert abs(sum(lp[i] for i in range(18) if i%3==1)-.5)<1e-12
                assert panel["gauss_link_total_donor_and_store_rungs"]==d
                k=panel["gauss_link_store_half_transfer_counts"]
                assert sum(k)==n and len(k)==d+1
                assert max(abs(v/n-math.comb(d,j)*.5**d) for j,v in enumerate(k))<eps
    return observations


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mutate-link",action="store_true")
    parser.add_argument("--require-full",action="store_true")
    flags=parser.parse_args()
    data=json.loads((HERE/"results.json").read_bytes())
    tables=check(data,flags.mutate_link)
    if flags.require_full:
        raise SystemExit("HOLD: native unrestricted tension and GeV/fm calibration remain open.")
    print(f"{tables} joint sign/level tables decoded; endpoint-connected native energy zero; mod-three link control resolved.")


if __name__=="__main__":
    main()
