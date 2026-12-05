"""Exact reference controls for opposing marked null fronts.

No native flight, optical clock, proper transverse record or physical
attachment of the Level 202 screen is inferred from these fixtures.
"""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent


def scalar(x):
    return str(x)


def ratio(a, b, o):
    # a,b are the final outgoing/ingoing readings and o is the shared launch.
    d = a-b
    if d <= 0:
        raise ValueError("Need a resolved positive outward–inward contrast")
    return (a+b-2*o)/d


def encloses(plus, minus, start, error):
    # Same independently bounded additive error on each of the three reads.
    # This rectangular interval ignores correlations conservatively.
    n, d = plus+minus-2*start, plus-minus
    d0,d1=d-2*error,d+2*error
    if d0 <= 0:
        raise ValueError("Outward–inward contrast unresolved at this precision")
    q=[a/b for a in (n-4*error,n+4*error) for b in (d0,d1)]
    return min(q), max(q)


def interior_growth_enclosure(plus, minus, start, error):
    if start <= error or plus+minus <= 2*error:
        raise ValueError("Unresolved interior arc scale")
    return ((plus+minus-2*error)/(2*(start+error)),
            (plus+minus+2*error)/(2*(start-error)))


def measure(r, h, c, gain, f):
    # f=(exp(H delta)-1)/H on an exponential branch, or delta for flat H=0.
    a,b,o=gain*(r+f*(h*r+c)),gain*(r+f*(h*r-c)),gain*r
    if min(o,a,b) <= 0:
        raise ValueError("Reference front has crossed its round centre")
    q=ratio(a,b,o)
    if q != h*r/c:
        raise ValueError("Calibration failed to cancel")
    return a,b,o,q


def controls():
    g, c, scale, e = F(5,4), F(1), F(3,7), F(1,1024)
    results, bounds = {}, {}
    for label,r,h,f in (
        ("matched_screen",F(1),F(1),g-1),
        ("half_horizon_radius",F(1,2),F(1),g-1),
        ("double_horizon_radius",F(2),F(1),g-1),
        ("flat",F(1),F(0),F(1,4)),
    ):
        a,b,o,q=measure(r,h,c,scale,f)
        low,high=encloses(a,b,o,e)
        if not low <= q <= high:
            raise ValueError("Reference value left the error interval")
        expected_one = label == "matched_screen"
        if (low <= 1 <= high) != expected_one:
            raise ValueError("Control did not distinguish the prescribed horizon test")
        bounds[label]=(low,high)
        results[label]={"outgoing_arc":scalar(a),"ingoing_arc":scalar(b),
                        "launch_arc":scalar(o),"ratio":scalar(q),
                        "feasible_ratio_range":[scalar(low),scalar(high)]}
    ks=sorted(bounds,key=lambda label: bounds[label][0])
    if any(bounds[a][1] >= bounds[b][0] for a,b in zip(ks,ks[1:])):
        raise ValueError("Finite error controls overlap")

    # Same interior shell gets a spurious unit ratio from changing only its
    # final inward angular pick-off. No alternate physical motion was added.
    a,b,o,q=measure(F(1,2),F(1),c,scale,g-1)
    if o/b != F(4,3) or ratio(a,b*F(4,3),o)!=1 or q!=F(1,2):
        raise ValueError("Angular relabeling failed to expose a false positive")
    # Both later emitting points lie strictly inside the central de Sitter
    # horizon, unlike a trial launched on the candidate horizon itself.
    if not (max(a,b)<scale and (a+b)/(2*o)==g):
        raise ValueError("Interior positive control lost accessibility or correct growth")
    small,large=interior_growth_enclosure(a,b,o,e)
    if not 1<small<=g<=large:
        raise ValueError("Interior growth is below precision of these controls")

    # Power-law expansion a(t)=(1+t)^2, between t=0 and 1, has
    # a(1)/a(0)=4 and c*a(1)*integral_0^1(1+t)^(-2)dt=2.
    # Its true event horizon radius at zero is integral_0^infinity =1.
    # Yet launching from R=2/3 gives equal inward endpoint areas.
    r = F(2,3)
    nonconstant = ratio(4*r+2,4*r-2,r)
    if nonconstant!=1 or r==1:
        raise ValueError("Nonconstant-expansion foil no longer separates the horizon")
    return {
        "scope":"Exact analytic controls only. No native or measured proper metric.",
        "common_reference_sector_gain":scalar(scale),
        "absolute_error_each_arc_read":scalar(e),
        "controls":results,
        "interior_vacuum_read":{"launch_radius":"1/2","outgoing_end_radius":scalar(a/scale),
            "ingoing_end_radius":scalar(b/scale),"horizon_radius":"1",
            "known_elapsed":"log(5/4)","growth_ratio":scalar(g),
            "feasible_growth_range":[scalar(small),scalar(large)]},
        "changed_inward_sector_spoof":{
            "true_ratio":"1/2","factor_applied_at_last_inward_pickoff_only":"4/3","false_ratio":"1",
        },
        "nonconstant_expansion_foil":{
            "scale_factor":"(1+t)^2","time_window":[0,1],"areal_radius_at_launch":"2/3",
            "actual_event_horizon_radius_at_launch":"1","falsely_compatible_ratio":"1",
        },
    }


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    text=json.dumps(controls(),indent=2)+"\n"
    if args.verify:
        if text!=(HERE/"paired-front.json").read_text():
            raise ValueError("Changed paired-front control receipt")
        print("Verified paired-front cancellation, finite discrimination and both foils")
    else:
        print(text,end="")


if __name__=="__main__":
    main()
