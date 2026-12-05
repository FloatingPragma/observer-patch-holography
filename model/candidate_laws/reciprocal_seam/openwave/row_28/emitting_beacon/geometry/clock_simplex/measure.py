"""Reconstruct one flat local cell from ten proper-clock comparisons.

This is a reference calibration plus a native event selection, not an
assignment of physical distances to the archived clocks and links.
"""

import argparse
from fractions import Fraction as F
from itertools import combinations
import json
from math import isqrt
from pathlib import Path

import sympy as s

from ...access.causal_growth import ARCHIVE, credited_parents, read_registered, require


HERE = Path(__file__).resolve().parent
DIM = 4
SKELETON = ((0,0,0,0),(4,0,0,0),(8,1,0,0),(12,0,1,0),(16,0,0,1),(20,1,1,1))


def proper_sq(a,b):
    d = [x-y for x,y in zip(a,b,strict=True)]
    return d[0]**2-sum(v*v for v in d[1:])


def read_matrix(points):
    return [[proper_sq(a,b) for b in points] for a in points]


def gram(reads):
    return s.Matrix(DIM,DIM,lambda a,b:
                    s.Rational(reads[a+1][b+1]-reads[0][a+1]-reads[0][b+1],2))


def cayley_check(reads,g):
    n = len(reads)
    m = s.Matrix(n+1,n+1, lambda i,j:
                (-reads[i-1][j-1] if i and j else int(i!=j)))
    require(m.det() == -16*g.det(), "Independent signed Cayley-Menger determinant differs")
    return int(m.det())


def outward_sqrt(q, scale=10**6):
    x = q * scale * scale
    i = isqrt(x.numerator//x.denominator)
    return F(i,scale), F(i+int(i*i!=x),scale)


def timing_box(transform,delta):
    # Each squared time has error <= delta. Off-diagonal Gram entries
    # contain a signed sum of three readings; diagonal entries use one.
    e = s.Matrix(DIM,DIM,lambda i,j: s.Rational(delta)*(1 if i==j else s.Rational(3,2)))
    t = transform.applyfunc(abs)
    rho = F(max(map(sum,(t.T*e*t).tolist())))
    require(rho<1, "Timing box cannot certify signature")
    # Each eigenvalue changes by at most the spectral norm, bounded
    # by the absolute max row sum of this symmetric error matrix.
    a = F(16)-rho
    b = F(16)+rho
    low = a*(1-rho)**3/24**2
    high = b*(1+rho)**3/24**2
    return rho,(outward_sqrt(low)[0],outward_sqrt(high)[1])


def predict_withheld(g, comparisons):
    # Project the new vector onto the first three basis vectors, a
    # nondegenerate 1+2 subspace. Their orthogonal complement is spacelike.
    a = g[:3,:3]
    require(a.det()<0,"Reference plane is degenerate or lacks a time direction")
    p = s.Matrix([(comparisons[i+1]-comparisons[0]+g[i,i])/2 for i in range(3)])
    v = g[:3,3]
    sub = lambda x,y:(x.T*a.inv()*y)[0]
    rise = -comparisons[0]-sub(p,p)
    last = g[3,3]-sub(v,v)
    require(rise>0 and last>0,"A fourth direction is not present in both vectors")
    dot = sub(p,v)
    delta = s.sqrt(rise*last)
    results = [-g[3,3]+comparisons[0]+2*(dot-x) for x in (delta,-delta)]
    require(all(z>0 for z in results),"A held candidate is not timelike")
    return results


def reference():
    r = read_matrix(SKELETON)
    require(all(r[i][j]>0 for i,j in combinations(range(len(r)),2)), "Reference is not timelike")
    marks = [row[:5] for row in r[:5]]
    g = gram(marks)
    a=s.Matrix([[1,-2,-3,-4],[0,1,0,0],[0,0,1,0],[0,0,0,1]])
    require(a.det()==1 and a.T*g*a==s.diag(-16,1,1,1),"Reference basis is not full 3+1")
    volume = s.sqrt(-g.det())/24
    require(volume == s.Rational(1,6),"Incorrect reference volume")

    # Withhold the P3--P4 clock. Keep the other nine squared times
    # identical while changing the metric and its volume.
    foil=[list(map(F,row)) for row in marks]
    foil[3][4]+=F(6,5)
    foil[4][3]+=F(6,5)
    h = gram(foil)
    delta = a.T*(h-g)*a
    sparse=s.zeros(4)
    sparse[2,3]=sparse[3,2]=s.Rational(3,5)
    require(delta==sparse and -h.det() == s.Rational(256,25),"Wrong unsurveyed length control")
    foil_volume=s.sqrt(-h.det())/24
    require(foil_volume==s.Rational(2,15),"Wrong alternate volume")

    comparisons = list(map(s.Rational,r[5][:4]))
    held = predict_withheld(g,comparisons)
    require(held==[10,14] and r[5][4] in held and 12 not in held,"Incorrect held clock forecast")
    rho, bounds=timing_box(a,F(1,1000))
    require(bounds[0]<F(1,6)<bounds[1] and F(2,15)<bounds[0],"Clock resolution fails to distinguish volumes")
    return {"scope":"Exact Minkowski clock controls, not measurements of native proper flight.",
            "squared_clock_intervals_on_first_five_events":marks,
            "lorentzian_gram":g.tolist(),
            "signed_cayley_menger_determinant":cayley_check(marks,g),
            "proper_cell_four_volume":str(volume),
            "omitting_one_read_permits": {"unsurveyed_pair":[3,4],
                "new_squared_interval":str(foil[3][4]),"same_other_squared_intervals":9,
                "other_proper_cell_volume":str(foil_volume)},
            "timing_error_box":{"independent_absolute_squared_time_error":"1/1000",
                "gram_operator_norm_upper_bound":str(rho),"volume_interval":list(map(str,bounds)),
                "rank_three_spatial_signature_survives":True},
            "five_event_calibration_predicts_held_clock":{"sixth_event_first_four_squared_reads":list(map(str,comparisons)),
                "two_possible_final_squared_reads":list(map(str,held)),
                "actual_held":r[5][4],"rejected_counterfactual":12}}


def native_targets(archive):
    ports,loads,words,manifest,digest=read_registered(archive,1)
    max_v,parents=credited_parents(ports,loads,words)
    bottom=(0,0)

    def paths(e):
        if e==bottom:
            yield (bottom,)
        for p in sorted(parents[e]):
            for prefix in paths(p):
                yield (*prefix,e)

    for v in range(5,max_v[0]+1):
        choices=[]
        for path in paths((0,v)):
            for middle in combinations(path[1:-1],4):
                chain=(path[0],*middle,path[-1])
                n_owner=len({p[0] for p in chain})
                if n_owner>=4:
                    choices.append((n_owner,chain,path))
        if choices:
            _,chain,trail=min(choices,key=lambda a:(-a[0],a[1],a[2]))
            break
    else:
        raise ValueError("No six-event common candidate on this native history")
    ranks=[v for _,v in chain]
    r=[[ (x-y)**2 for y in ranks[:5]] for x in ranks[:5]]
    g=gram(r)
    vv=s.Matrix(ranks[1:5])
    require(g == -vv*vv.T and g.rank()==1,"Hop-gap foil does not collapse in the predicted way")
    require(all(x in parents[y] and y[1]==x[1]+1 for x,y in zip(trail,trail[1:])),
            "Recorded causal trail loses custody or skips ranks")
    return {"scope":"Native ordered targets only. No diagonal free-carried clock read is supplied.",
            "level":1,"manifest_sha256":manifest,"journal_sha256":digest,
            "anchor_observer_and_version":bottom,"upper_tip_on_same_observer":chain[-1],
            "observer_local_Planck_commit_calibration_tick_span":chain[-1][1],
            "earliest_six_event_chain_with_four_local_owners":chain,
            "edge_verified_custody_path":trail,
            "clock_control_if_all_cross_reads_were_naively_version_gaps":{
                "gram_rank":1,"four_volume":0}}


def report(archive):
    record = {"native_targets":native_targets(archive),"reference_fixture":reference()}
    return json.dumps(record,indent=2,default=str)+"\n"


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,default=ARCHIVE)
    p.add_argument("--verify",action="store_true")
    args=p.parse_args()
    result=report(args.archive)
    if args.verify:
        require(result==(HERE/"clock-simplex.json").read_text(),"Different clock simplex receipt")
        print("Verified Level 1 clock targets, exact flat cell, and held clock comparison")
    else:
        print(result,end="")


if __name__=="__main__":
    main()
