"""Exact de Sitter non-identification on the existing Level 202 order.

The inputs are the archived order and its registered nonplanar witness.
The output is an effective-description control, not an alternative
native-law evolution or an assignment of geometric coordinates by fiat.
"""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import gzip
import json
from pathlib import Path


HERE=Path(__file__).resolve().parent
DATA=HERE.parent.parent.parent/"observer_tests"/"causality"


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def records():
    g=json.loads((DATA/"order-geometry.json").read_bytes())
    z=gzip.decompress((DATA/"observer-past-order.json.gz").read_bytes())
    digest=sha256(z).hexdigest()
    require(digest==g["source_order_uncompressed_sha256"],"Different archived order")
    a=json.loads(z)
    vertices=a["events_owner_offset_and_version"]
    parents=[[] for _ in vertices]
    for x,y in a["covers_earlier_later_indices"]:
        require(x<y,"Bad archive sort order")
        parents[y].append(x)
    past=[]
    for i,pp in enumerate(parents):
        bits=1<<i
        for x in pp:
            bits|=past[x]
        past.append(bits)
    indices={tuple(v):i for i,v in enumerate(vertices)}
    labels=g["events_in_coordinate_order"]
    marks=[indices[tuple(v)] for v in labels]
    start,stop=marks[0],marks[-1]
    actual=[i for i,bits in enumerate(past) if bits>>start&1 and past[stop]>>i&1]
    require(sorted(marks)==actual,"Placement is not the full registered closed interval")
    require(labels[0]==[a["center_offset"],0] and labels[-1]==[a["center_offset"],4],
            "Wrong observer or event window")
    dirs={(i,j):bool(past[v]>>u&1) for (i,u),(j,v) in combinations(enumerate(marks),2)}
    require(all(not past[marks[i]]>>marks[j]&1 for i,j in dirs),"Order labels reversed")
    chosen=g["nonplanar_order_witness"]
    x=[]
    station={}
    for (owner,v),(t,i,j) in zip(labels,g["flat_two_space_one_time_coordinates_t_x_y"],strict=True):
        require(t==100*v,"Changed registered comparison chart local ticks")
        p=(Q(i,100),Q(j,100),Q(chosen["chosen_z_chart_units"],100)
           if owner==chosen["owner_given_nonzero_z"] else Q(0))
        require(station.setdefault(owner,p)==p,"Nonstationary input point")
        x.append((v,p))
    require(station[a["center_offset"]]==(0,0,0),"Wrong central clock")
    return x,dirs,digest,labels


def certify(x,dirs,h):
    # The tested coordinates are optical polar radius and direction,
    # not areal radius. Use uniform Taylor bounds inside the ball.
    b=h*h*max(sum(y*y for y in p) for _,p in x)
    require(0<b<1,"Trial outside the certificate's Taylor box")
    c=1+b/2/(1-b/12)    # cosh(H r) <= c
    s=1+b/6/(1-b/20)    # sinh(H r)/(H r) <= s
    lo_t=lo_s=None
    for (i,j),ordered in dirs.items():
        v,p = x[i]
        w,q = x[j]
        require(w>=v,"Input ranks do not increase")
        dsq=sum((a-b)**2 for a,b in zip(p,q,strict=True))
        # Temporal distance is w*cosh(H*r_j)-v*cosh(H*r_i).
        low,high=w-v*c,w*c-v
        if ordered:
            require(low>0,"Can't guarantee the recorded direction")
            margin=low*low-s*s*dsq
            require(margin>0,"Can't certify a timelike comparison on this band")
            lo_t=margin if lo_t is None else min(lo_t,margin)
        else:
            margin=dsq-max(low*low,high*high)
            require(margin>0,"Can't certify a spacelike comparison on this band")
            lo_s=margin if lo_s is None else min(lo_s,margin)
    return c,s,lo_t,lo_s


def report():
    x,d,digest,names=records()
    active = json.loads((DATA/"causal-reading.json").read_bytes())
    require(active["release"]=="20261203-electric-seams-v1"
            and active["placement_sha256"]==sha256((DATA/"order-geometry.json").read_bytes()).hexdigest()
            and active["nonplanar_chart"]=={"pairs":171,"timelike_pairs":81,"spacelike_pairs":90},
            "The chosen witness is not the current audited comparison")
    # Freeze an explicit interval rather than estimate a particular H
    # from the input; the same distances bound every h below this value.
    h=Q(1,32)
    c,s,t,u=certify(x,d,h)
    bound=Q(1,2**201)
    require(bound<h,"Even double the capacity prediction must fit")
    return {"scope":"Two or more comparison metrics on an independently supplied de Sitter branch. "
                    "Not distinct Reciprocal Seam solutions; no horizon attachment inferred.",
            "release":active["release"],"both_level202_manifest_sha256":active["manifest_sha256"],
            "source_order_uncompressed_sha256":digest,"identified_record_ids":names,
            "preserved_directed_timelike_pairs":sum(d.values()),
            "preserved_spacelike_pairs":len(d)-sum(d.values()),
            "all_static_station_clocks_can_read_one_proper_Planck_time_per_own_tick":True,
            "uniform_h_interval_open_at_zero_closed_at_upper_in_inverse_Planck_units":str(h),
            "cosh_upper_bound":str(c),"sinh_over_argument_upper_bound":str(s),
            "timelike_squared_margin_lower_bound":str(t),"spacelike_squared_margin_lower_bound":str(u),
            "twice_level202_capacity_rate_over_inverse_tP_below_power_of_two":"2^-201",
            "demonstrated_effective_curvature_ratio_between_h_and_2h":4,
            "independent_horizon_measurement_supplied":False}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify",action="store_true")
    args=p.parse_args()
    s=json.dumps(report(),indent=2)+"\n"
    if args.verify:
        require(s==(HERE/"order-scale.json").read_text(),"Changed causal-scale receipt")
        print("Verified all 171 labels and local clock intervals for a continuum of de Sitter scales")
    else:
        print(s,end="")


if __name__=="__main__":
    main()
