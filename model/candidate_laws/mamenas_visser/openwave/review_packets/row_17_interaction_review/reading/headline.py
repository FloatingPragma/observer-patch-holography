"""Read the deposited finite numerator/denominator records using the standard library."""
import argparse
import cmath
import json
import math
from pathlib import Path

HERE=Path(__file__).resolve().parent


def signed(n):
    p,m=n
    return (p-m)/(p+m)


def phase(bank,stop,words,modes,near,comparisons):
    xy=bank["XY_word_mode_bright_dark"][str(stop)]
    axes=[]; mins=[]
    for x in xy:
        bins=[x[w][m] for w in words for m in modes]
        total=[sum(v[i] for v in bins) for i in (0,1)]
        axes.append(signed(total));mins.append(sum(total))
    z=complex(*axes)
    raw=cmath.phase(z)
    omega=(raw+2*math.pi*round((stop*near-raw)/(2*math.pi)))/stop
    eps=math.sqrt(4*math.log(2*comparisons/.01)/min(mins))
    return omega,math.asin(eps/abs(z))/stop


def sum_calibration(records):
    total=err=0.
    for x,y in records:
        z=complex(signed(x[:2]),signed(y[:2]))
        total+=cmath.phase(z)
        delta=math.sqrt(4*math.log(2*65536/.01)/min(sum(x[:2]),sum(y[:2])))
        err+=math.asin(delta/abs(z))
    return total,err


def primary(records,key):
    out={}
    for lab in ("east","west"):
        vals=[]
        for arm in ("joined","separated"):
            b=records[key]["01"][lab][arm]["balanced"]
            coarse,coarse_err=phase(b,1,(0,1),(0,1),.6,256)
            held,err=phase(b,4,(0,1),(0,1),coarse,256)
            assert abs(coarse-held)+err+coarse_err<math.pi/4
            vals.append((held,err))
        out[lab]=[vals[0][0]-vals[1][0],sum(k[1] for k in vals)]
    return out


def fixed_witnesses(rec):
    out={}
    for name,surveys in rec["all_site_witness_banks"].items():
        out[name]={}
        for key,arms in surveys.items():
            diffs={}
            for station in ("east","west"):
                values=[]
                for arm in ("joined","separated"):
                    data=arms[arm][station]
                    theta,ctol=sum_calibration(data["one_site_XY_plus_minus_other"])
                    obs,tol=phase(data["ramsey"],4,(0,),(0,1),theta,65536)
                    assert abs(obs-theta)+ctol+tol<math.pi/4
                    assert abs(obs-data["posted_width"])<=tol
                    values.append((obs,tol))
                diffs[station]=[values[0][0]-values[1][0],sum(t for _,t in values)]
            out[name][key]=diffs
    return out


def composite_return(rec):
    diffs={}
    dat=rec["composite"]["calendars"]["ascending/determinant"]
    for lab in ("east","west"):
        x=[]
        for arm in ("joined","separated"):
            trial=dat[lab][arm]
            groups=trial["ramsey"]["XY_word_mode_bright_dark"]["1"][0]
            total=[sum(v[1][i] for v in groups) for i in (0,1)]
            radius=math.sqrt(2*math.log(64/.01)/sum(total))
            assert sum(t[0] for t in trial["modal_resolved_floor_bright_dark"])==0
            x.append((signed(total),radius))
        delta,radius=x[0][0]-x[1][0],sum(c[1] for c in x)
        assert delta>radius and radius<.011
        diffs[lab]=[delta,radius]
    return diffs


def check(rec):
    s=1/math.sqrt(6)
    curves=lambda t:math.pi*math.sqrt(5)*t*math.sqrt(4+t*t)/20
    formula=curves(2*s)-2*curves(s)
    p=rec["pair"]["01"]["exact"]["connected_by_matched_blank_word"]
    assert abs(p["01"]-formula)<1e-11 and p["00"]<0<p["11"]
    main=primary(rec,"pair"); null=primary(rec,"pair_without_commutator")
    assert all(v-e>0 for v,e in main.values()) and all(abs(v)<e for v,e in null.values())
    widths=fixed_witnesses(rec)
    for ch in ("4He_n","4He_p"):
        assert all(v-e>0 for r in widths[ch].values() for v,e in r.values())
    exhaustive=rec["all_site_full_cell"]
    assert all(r["connected"]<0 for ch in ("2H_n","3H_n","3He_p","6He_2n")
               for r in exhaustive[ch].values())
    face=rec["composite"]["calendars"]
    assert all(r["connected_resolved_width"]<-.58 for c in face.values() for r in c.values())
    assert rec["stationarity_and_sector"]["opposite_sector_block_norm_max"]==0
    for lab in rec["stationarity_and_sector"]["independent_census"].values():
        for c in lab["six_catalogue_faces"].values():
            assert c["candidate_daughter_9"]==0 and c["enrolled_parent_8"]==2**21
    for lab in rec["determinant_and_charge_witness"].values():
        for key,a in lab.items():
            for x in a["analysis_basis_by_27_tags"]:
                assert sum(x)==32768
                assert sum(n for i,n in enumerate(x) if len({i//9,(i//3)%3,i%3})<3)==0
            assert sum(a["reference_count_100_010_001"])==32768 and key==a["terminal_sector"]
    return {"balanced_exact_radians":formula,"observed_held_phase_and_99pct_radius":main,
            "composite_populated_X_return_differences_and_simultaneous_radii":composite_return(rec),
            "changed_law_observed_and_radius":null,"both_4He_fixed_extrema_calendars":{c:widths[c] for c in ("4He_n","4He_p")},
            "whole_cell_exact_ranges":{c:[min(r["connected"] for r in a.values()),max(r["connected"] for r in a.values())]
                                       for c,a in exhaustive.items()}}


def all_partitions(data):
    exact=data["all_partitions"]
    assert len(exact)==8
    finite=fixed_witnesses({"all_site_witness_banks":data["held_banks"]})
    released="0P1N+0P1N+1P0N+1P0N"
    assert all(x["connected"]<-.64 for x in exact[released].values())
    assert all(v+e<-.63 for r in finite[released].values() for v,e in r.values())
    return {k:[min(x["connected"] for x in r.values()),max(x["connected"] for x in r.values())]
            for k,r in exact.items()}


if __name__=="__main__":
    parser=argparse.ArgumentParser(__doc__)
    parser.add_argument("receipt",nargs="?",type=Path,default=HERE/"RESULTS.json")
    parser.add_argument("--partitions",type=Path,default=HERE/"PARTITIONS.json")
    args=parser.parse_args()
    result=check(json.loads(args.receipt.read_text()))
    result["complete_four_stock_fragment_partitions"]=all_partitions(json.loads(args.partitions.read_text()))
    print(json.dumps(result,indent=2))
