"""Decode persistence and regional enclosure from shared public-word receipts."""
import json
import sys
from collections import Counter

# Isolated Python omits even this directory. Add only the directory containing
# the shipped, standard-library count decoder.
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from headline import (BOUND_BUDGET, HERE, branch_arc, load_counts, measured_directions,
                      same_readout, spherical_amplitude, summarize, turns)


def closed_region_degrees(packet, mesh, regions):
    axes, errors, _ = measured_directions(packet["spin"] + packet["cap_spin"])
    if axes is None:
        return {name: None for name in regions}
    arcs = []
    for i,j,k in mesh:
        z = spherical_amplitude(axes[i],axes[j],axes[k])
        bound = .75*(errors[i]+errors[j]+errors[k])+1e-12
        arcs.append(branch_arc(z,bound))
    output = {}
    for name, region in regions.items():
        oriented = []
        for i, sign in region:
            arc = arcs[i]
            if arc is not None and sign == -1:
                arc = (-arc[1],-arc[0])
            oriented.append(arc)
        output[name] = turns(oriented,range(len(oriented)),closed=True)
    return output


def validate_regions(mesh, regions, faces):
    if list(map(tuple,mesh[:20])) != list(map(tuple,faces)) or set(regions) != {"north","south","belt","whole"}:
        raise ValueError("unexpected regional enclosure")
    total = Counter()
    for name, region in regions.items():
        boundary = Counter()
        for i, sign in region:
            if sign not in (-1,1):
                raise ValueError("invalid oriented face")
            a,b,c = mesh[i]
            for u,v in ((a,b),(b,c),(c,a)):
                boundary[tuple(sorted((u,v)))] += sign*(1 if u<v else -1)
            total[i] += sign*(-1 if name=="whole" else 1)
        if any(boundary.values()):
            raise ValueError("open boundary on a claimed closed region")
    if any(total.values()) or list(map(tuple,regions["whole"])) != [(i,1) for i in range(20)]:
        raise ValueError("regional chains fail reunion")


def read_release(raw):
    stations = (910401,910402)
    words = (731011,731012)
    arms = ("fresh_full","fresh_cut")
    trials = summarize(raw)
    validate_regions(raw["mesh"],raw["regions"],raw["faces"])
    booked = {(x["word"],x["arm"]):x for x in raw["schedules"]}
    if set(booked) != {(word,arm) for word in words for arm in arms}:
        raise ValueError("missing continuation schedule")
    expected = {(w,a,i,s) for w in words for a in arms for i in range(91) for s in stations}
    actual = {(p["word"],p["arm"],p["visit"],p["station"]) for p in raw["packets"]}
    if expected != actual:
        raise ValueError("incomplete continuation station panel")
    for (word,arm), schedule in booked.items():
        visits = schedule["opportunities"]
        if len(visits) != 90:
            raise ValueError("incomplete offered-seam record")
        for i, visit in enumerate(visits):
            edge, counts = visit["edge"],visit["counts"]
            cut = arm=="fresh_cut" and i < 30 and ((edge[0] in raw["north_ports"]) != (edge[1] in raw["north_ports"]))
            if cut != (counts is None):
                raise ValueError("continuation wiring mismatch")
            if counts is not None:
                if set(counts) != {"aa","bb","ab"} or any(
                    c["yes"]+c["no"]!=2**17 or min(c["yes"],c["no"])<0 for c in counts.values()):
                    raise ValueError("incomplete live setting")
    budget = trials["bounds_allocated"] + 43600
    regions, cap_trials = [], 0
    for p in raw["packets"]:
        scheduled = p["arm"] == "fresh_cut" and p["visit"] in (0,30,60,90)
        if scheduled != ("cap_spin" in p):
            raise ValueError("capped panel differs from the design")
        if scheduled:
            if len(p["cap_spin"]) != 2 or any(len(c)!=3 or any(len(b)!=3 for b in c) for c in p["cap_spin"]):
                raise ValueError("incomplete independent cap calibration")
            cap_trials += sum(sum(b) for c in p["cap_spin"] for b in c)
            budget += 6
            record = {k:p[k] for k in ("word","arm","visit","station")}
            record["regions"] = closed_region_degrees(p,raw["mesh"],raw["regions"])
            regions.append(record)
    if budget > BOUND_BUDGET:
        raise ValueError("combined counting budget exceeded")
    trials["combined_bound_count"] = budget
    trials["trials"]["cap_spin"] = cap_trials
    trials["enclosures"] = regions
    return trials


if __name__ == "__main__":
    result = read_release(load_counts(HERE/"retention_counts.json.gz"))
    if not same_readout(result,json.loads((HERE/"retention_results.json").read_text())):
        raise SystemExit("continuation differs from the published count replay")
    for word in (731011,731012):
        for arm in ("fresh_full","fresh_cut"):
            timeline = [r for r in result["readings"] if r["arm"]==arm and r["word"]==word and r["station"]==910401]
            for name in ("cyclic_winding","axis_degree"):
                departures = [(r["visit"],r[name]["integer"]) for r in timeline if r[name]["integer"] not in (None,1)]
                print(word,arm,name,"first departure",departures[:1], "resolved departures",len(departures))
