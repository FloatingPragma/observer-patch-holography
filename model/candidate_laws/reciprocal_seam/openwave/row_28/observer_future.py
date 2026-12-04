"""Authenticate observer 0's common prefix and audit finite-horizon identifiability."""
import argparse
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from struct import iter_unpack

HERE = Path(__file__).resolve().parent
CAUSAL = HERE.parents[1] / "observer_tests/causality"
ARCHIVE = Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations")
STOP = 6


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(raw):
    return sha256(raw).hexdigest()


def run_cut(archive, run, known):
    manifest_bytes = (archive/run/"manifest.json").read_bytes()
    manifest_sha = digest(manifest_bytes)
    require(manifest_sha == known["manifest_sha256"][run],"Unregistered slice")
    m = json.loads(manifest_bytes)
    require(m["run"] == run and m["release"] == known["release"], "Different run")

    def checked(name):
        raw = (archive/name).read_bytes()
        entry = m["files"][name]
        require(len(raw) == entry["bytes"] and digest(raw) == entry["sha256"], "Changed " + name)
        return json.loads(raw)

    r = checked(m["receipt"])
    pfx = "api/" + run + "/"
    versions = checked(pfx + "versions.json")
    name = pfx + "version-entries.bin"
    size = m["files"][name]["bytes"]
    require((archive/name).stat().st_size == size,"Wrong indexed length")
    require(versions["entries_sha256"] == m["files"][name]["sha256"] and
            versions["observer"] == r["observer_native_address"],"Changed receiver journal")
    offsets = versions["offsets"][:STOP+2]
    width = versions["entry_bytes"]
    require(width == 9 and offsets[0] == 0, "Unexpected journal format")
    with (archive/name).open("rb") as f:
        raw = f.read(width*offsets[-1])
    require(len(raw) == width*offsets[-1] and digest(raw)==known["first_receipt_prefix_sha256"],
            "Receiver prefix differs from the certified causal comparison")
    pairs = [list(x) for x in iter_unpack("<QB",raw)]
    require(len(pairs)==known["replayed_central_first_receipts"] and
            pairs[0][0] == known["centre_offset"] and
            int(r["observer_native_address"])-int(r["key_offset_base"]) == known["centre_offset"],
            "Wrong prefix observer")
    require(not r["closure_certified"] and r["first_halo_version"]==r["last_exact_version"]+1,
            "Expected a slice cutoff and an unobserved reachable halo")
    return {"manifest_sha256":manifest_sha,
            "central_receipt_sha256":m["files"][m["receipt"]]["sha256"],
            "centre_native_offset":known["centre_offset"], "bounded_common_prefix_sha256":digest(raw),
            "common_prefix_records_by_version": [b-a for a,b in zip(offsets,offsets[1:])],
            "common_prefix_records_checked":len(pairs),
            "exact_local_endpoint_not_proper_time":r["last_exact_version"], "first_halo_version":r["first_halo_version"],
            "distinct_certified_origins":r["origin_count"],"closed_worldline":False}


def chart_test(known):
    raw = (CAUSAL/"order-geometry.json").read_bytes()
    require(digest(raw) == known["placement_sha256"],"Different causal placement")
    d = json.loads(raw)
    events = d["events_in_coordinate_order"]
    xyz = d["flat_two_space_one_time_coordinates_t_x_y"]
    y = d["nonplanar_order_witness"]
    points = [(*p,y["chosen_z_chart_units"] if owner==y["owner_given_nonzero_z"] else 0)
              for (owner,_),p in zip(events,xyz,strict=True)]
    causal_raw = decompress((CAUSAL/"observer-past-order.json.gz").read_bytes())
    require(digest(causal_raw)==d["source_order_uncompressed_sha256"],"Different saved read-from order")
    order = json.loads(causal_raw)
    ids = {tuple(e):i for i,e in enumerate(order["events_owner_offset_and_version"])}
    parents = [[] for _ in ids]
    for u,v in order["covers_earlier_later_indices"]:
        require(u<v,"Noncausal cover order")
        parents[v].append(u)
    closure = []
    for i,ps in enumerate(parents):
        mask = 1<<i
        for p in ps:
            mask |= closure[p]
        closure.append(mask)
    home=known["centre_offset"]
    start,tip=ids[home,0],ids[home,4]
    members={i for i in range(tip+1) if (closure[tip]>>i)&(closure[i]>>start)&1}
    indices=[ids[tuple(e)] for e in events]
    require(set(indices)==members,"Chart has the wrong observer events")
    squares = []
    for i,j in combinations(range(len(points)),2):
        a,b=points[i],points[j]
        sq = (b[0]-a[0])**2-sum((z-x)**2 for x,z in zip(a[1:],b[1:],strict=True))
        pred = bool((closure[indices[j]]>>indices[i])&1)
        rev = bool((closure[indices[i]]>>indices[j])&1)
        require(sq != 0 and pred==(sq>0 and a[0]<b[0]) and rev==(sq>0 and b[0]<a[0]),
                "One of the individual chart pairs disagrees with the saved order")
        squares.append(sq)
    sizes = {"pairs":len(squares),"timelike_pairs":sum(v>0 for v in squares),
             "spacelike_pairs":sum(v<0 for v in squares)}
    require(sizes==known["nonplanar_chart"],"Placement counts differ")
    return sizes | {"events":len(points),"maximum_chart_time_not_local_version":max(p[0] for p in points),
                    "order_placement_sha256":digest(raw),"role":"Comparison chart on the same finite records"}


def tail_certificates():
    # At the comparison cut set the chart units c = a(T) = 1 and use
    # a smooth switch on u in [0,1]. After u=1 both finite arms have
    # optical rate exp[-H(u-1)], with exact integral 1/H.
    # On [0,1] that rate in the convex blend with 1 is < exp(H).
    # For H=1/8 this is <2, and for H=1 it is <3 (elementary series).
    arms=[("slow_vacuum_tail",Q(1,8),2),("fast_vacuum_tail",Q(1),3)]
    results={}
    for name,h,max_transient in arms:
        tail = 1/h
        results[name]={"inverse_time_units":str(h),"tail_after_transition_integral":str(tail),
                       "horizon_radius_bounds_open_at_transition_intercept":
                       [str(tail),str(tail+max_transient)]}
    require(Q(results["fast_vacuum_tail"]["horizon_radius_bounds_open_at_transition_intercept"][1]) <
            Q(results["slow_vacuum_tail"]["horizon_radius_bounds_open_at_transition_intercept"][0]),
            "Continuation controls need disjoint intervals")
    return {"controls_only":True,"same_flat_optical_prefix_through_any_finite_proper_cut":True,
            "finite":results,"constant_optical_rate_tail":"divergent integral, no observer event horizon",
            "conclusion":"Same finite recent records do not identify either existence or radius without a late-branch/continuation input."}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,default=ARCHIVE)
    p.add_argument("--verify",action="store_true")
    args=p.parse_args()
    k=json.loads((CAUSAL/"causal-reading.json").read_bytes())
    out=json.dumps({"release":k["release"],"cuts":{x:run_cut(args.archive,x,k)
         for x in ("level202-r3000","level202-r7904")},"local_placement":chart_test(k),
         "horizon_continuation_controls":tail_certificates()},indent=2)+"\n"
    if args.verify:
        require(out==(HERE/"observer-future.json").read_text(),"Observer proof receipt changed")
        print("Verified observer 0's bounded records, 171 exact pair checks and disjoint future-control intervals.")
    else:
        print(out,end="")


if __name__=="__main__":
    main()
