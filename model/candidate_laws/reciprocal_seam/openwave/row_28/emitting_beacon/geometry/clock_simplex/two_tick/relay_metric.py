"""Compare the conditional geodesic and the actual relay itinerary."""

import argparse
from fractions import Fraction as F
from itertools import pairwise
from hashlib import sha256
import json
from pathlib import Path

from ..measure import outward_sqrt
from .custody import TRACK, require


HERE = Path(__file__).resolve().parent


def number(x):
    return str(x)


def report():
    raw = (HERE.parent.parent/"candidate"/"placement.json").read_bytes()
    a = json.loads((HERE.parent/"held-arm.json").read_text())
    p = json.loads(raw)
    custody = json.loads((HERE/"custody.json").read_text())
    require(a["chart_receipt_sha256"]==sha256(raw).hexdigest(),"Changed frozen chart family")
    require(custody["unique_book_custody_path"]==list(map(list,TRACK))
            and custody["manifest_sha256"]==a["manifest_sha256"]==p["manifest_sha256"],
            "Route and chart evidence come from different releases")
    result={}
    k=p["chart_units_per_Planck_time_or_Planck_time_times_c"]**2
    for j,name in enumerate(a["conditional_charts"]):
        pos = p[name]["station_positions"]

        def timed_leg(from_event,to_event):
            o,t=from_event
            z,w=to_event
            dx=F(sum((u-v)**2 for u,v in zip(pos[str(o)],pos[str(z)],strict=True)),k)
            return (w-t)**2-dx

        direct = timed_leg(TRACK[0],TRACK[-1])
        require(str(direct)==a["predicted_squared_proper_times_in_Planck_units"][j],
                "Chart geodesic differs from frozen test")
        s=[timed_leg(x,y) for x,y in pairwise(TRACK)]
        require(min(s)>0,"A model assigns a non-timelike relay leg")
        low,high = map(sum,zip(*(outward_sqrt(q) for q in s)))
        require(0<low<=high<2 and high<outward_sqrt(direct)[0],"Wrong broken-path control")
        err = F(1,8)
        require(low-err>1 if j==0 else high+err<1,"The first-tick control is not robust")
        require(low-err-F(3,8)>1 if j==0 else high+err<1,
                "The asymmetric proper path guard changed")
        result[name]={"endpoint_geodesic_squared":number(direct),
                      "route_geodesic_piece_squares":list(map(number,s)),
                      "sum_of_route_leg_proper_times":list(map(number,(low,high))),
                      "second_tick_at_stop_on_route_even_if_ideal_proper_clock":False,
                      "first_tick_at_stop_on_route_if_all_four_pieces_qualified":j==0}
    return {"scope":"Predictions under two stated stationary affine charts, "
                     "not a measurement of proper time on any recorded transfer.",
            "manifest_sha256":p["manifest_sha256"],"journal_sha256":p["journal_sha256"],
            "named_relay_records":TRACK,"unit":"Planck times in supplied effective charts",
            "conditional_relay_control":{"arrivals_and_departures_share_each_mark":True,
                "each_hop_is_a_timelike_geodesic_in_same_chart":True,
                "no_extra_dwell_or_phase_error_by_construction":True,
                "first_tick_comparison_error_guard":"1/8",
                "rank_three_first_tick_survives_total_leg_duration_deficit_up_to":"3/8",
                "planar_first_tick_excluded_even_for_non_geodesic_legs_visiting_the_same_marks":True,
                "chart_predictions":result}}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify",action="store_true")
    args=p.parse_args()
    out=json.dumps(report(),indent=2)+"\n"
    if args.verify:
        require(out==(HERE/"relay-metric.json").read_text(),"Relay time forecast changed")
        print("Verified both frozen charts' distinct straight- and broken-path predictions")
    else:
        print(out,end="")


if __name__ == "__main__":
    main()
