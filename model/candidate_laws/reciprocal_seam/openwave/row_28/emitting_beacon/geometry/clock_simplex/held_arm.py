"""Book the most separated proper-clock forecast on common Level 1 events."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from ...access.causal_growth import ARCHIVE, credited_parents, read_registered, require
from .measure import outward_sqrt


HERE = Path(__file__).resolve().parent
BASE = HERE.parent/"candidate"/"placement.json"


def ancestors(parents):
    a = {}
    for e in sorted(parents, key=lambda i: (i[1],i[0])):
        a[e] = {e}.union(*(a[x] for x in parents[e]))
    return a


def separation(intervals):
    a,b = sorted(intervals)
    return b[0]-a[1], b[1]-a[0]


def receipt(archive):
    ports,loads,words,manifest,digest = read_registered(archive,1)
    last,parents = credited_parents(ports,loads,words)
    past = ancestors(parents)
    raw=BASE.read_bytes()
    j=json.loads(raw)
    require(manifest == j["manifest_sha256"] and digest == j["journal_sha256"],
            "Coordinate hypotheses were built on a different archive")
    names = ("frozen_rank_three","post_holdout_planar_refit")
    coords = [j[k]["station_positions"] for k in names]
    scale = j["chart_units_per_Planck_time_or_Planck_time_times_c"]
    survey = (0,4)
    known = set.intersection(*({p for p in past[o,last[o]] if (o,0) in past[p]}
                               for o in survey))
    usable = [p for p in known if all(str(p[0]) in c for c in coords)]
    result = []
    for b in usable:
        for a in past[b]:
            if a not in usable or b[0]==a[0] or b[1]<=5:
                continue
            spatial = [F(sum((x-y)**2 for x,y in zip(c[str(a[0])],c[str(b[0])],strict=True)),scale**2)
                       for c in coords]
            times_sq = [(b[1]-a[1])**2-d for d in spatial]
            if min(times_sq) <= 0:
                continue  # Not a joint timelike comparison of these two charts.
            enclosure = [outward_sqrt(t) for t in times_sq]
            result.append((a,b,spatial,times_sq,enclosure,separation(enclosure)))
    require(bool(result),"No shared held clock target")
    a,b,spatial,times_sq,enclosure,best = min(result,key=lambda u:(-u[5][0],u[1][1],u[0],u[1]))
    # Repeated arm types produce equal scores. Certify the maximum via
    # rigorous enclosing gaps for every distinct pair of squared values.
    require(all(u[5][1] < best[0] or sorted(u[3])==sorted(times_sq) for u in result),
            "Search precision cannot certify the maximum")
    require((a,b)==((8,2),(1,6)), "Best common held target changed")
    require(times_sq[0] > 4 > times_sq[1], "Two ticks cannot distinguish the hypotheses")
    eps = F(1,8)
    require(enclosure[0][0]-eps > 2 > enclosure[1][1]+eps,"Chosen timing guard is too large")
    return {
        "scope":"Exact predictions from two fitted stationary charts. No proper arm has been measured.",
        "manifest_sha256":manifest,"journal_sha256":digest,"chart_receipt_sha256":sha256(raw).hexdigest(),
        "agreeing_observers_with_local_tip": [[o,last[o]] for o in survey],
        "joint_interval_events_across_given_charts": len(usable),
        "eligible_known_ordered_held_cross_owner_pairs":len(result),
        "policy":"Maximize predicted proper duration contrast, then earliest receive version. No held clock values used.",
        "named_start_and_stop_events": [a,b],
        "conditional_charts":list(names),
        "predicted_squared_proper_times_in_Planck_units":list(map(str,times_sq)),
        "predicted_proper_times_in_Planck_time_units": [list(map(str,e)) for e in enclosure],
        "predicted_spatial_distances_squared_in_light_Planck_units":list(map(str,spatial)),
        "matched_start_clock_experiment":{
            "check_second_proper_tick_precedes_stop_event": [True,False],
            "total_elapsed_time_error_allowed_in_Planck_times":str(eps),
        },
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,default=ARCHIVE)
    p.add_argument("--verify",action="store_true")
    a=p.parse_args()
    out = json.dumps(receipt(a.archive),indent=2)+"\n"
    if a.verify:
        require(out==(HERE/"held-arm.json").read_text(),"Held forecast changed")
        print("Verified shared event pair and second-tick discrimination")
    else:
        print(out,end="")


if __name__ == "__main__":
    main()
