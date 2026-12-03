"""Follow the signed response to a one-unit sharp preparation through certified contacts."""

import argparse
from collections import Counter
from functools import cache
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from model.candidate_laws.reciprocal_seam.thermal_probes.charge.switch import (
    SwitchedSource, build_table, file_hash
)
from model.candidate_laws.reciprocal_seam.openwave.row_30.cross_level import (
    level13_rows, level202_rows, require
)

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "runs"
RADIUS = 64


def repair(a, b):
    return (1, 1) if {a,b} == {0,2} else (a,b)


def contacts(reader):
    @cache
    def read(owner):
        peers, row = reader(owner)
        require(row[47] == 1, "Uncertified receiver")
        events = []
        for slot, peer in enumerate(peers):
            others, opposite = reader(peer)
            back = others.index(owner)
            word = int(row[4+slot])
            a, b, kind = word & 3, (word>>2) & 3, word>>4
            order = int(row[8+2*slot]) + 256*int(row[9+2*slot])
            require(opposite[47] == 1 and opposite[4+back] == 16*kind+4*a+b,
                    "Contradictory shared load reading")
            require(order == int(opposite[8+2*back]) + 256*int(opposite[9+2*back]),
                    "Nonreciprocal order")
            admitted = bool(int(row[7]) & (1<<slot) and int(opposite[7]) & (1<<back))
            require(admitted == (order>0) == (kind!=3), "Lost mutual enrollment")
            if admitted:
                require(kind == int({a,b}=={0,2}), "Unexpected original decision")
                events.append((order, peer, a, b, slot))
        events.sort()
        require(len({e[0] for e in events})==len(events), "Tied order at observer")
        q = int(row[0])
        for _, _, a, b, _ in events:
            require(a == q, "Inconsistent successive pre-contact load")
            q = repair(a,b)[0]
        require(q == row[1], "Final booking does not close the local history")
        return events
    return read


def disk(reader, center, radius):
    frontier, seen = {center}, {center}
    for _ in range(radius):
        frontier = {other for a in frontier for other in reader(a)[0]} - seen
        seen.update(frontier)
    return sorted(seen)


def trace(events, source, delta, dilute=False):
    # Until the intervention touches a pair, its two readings equal those of the sham.
    # A one-unit signed difference leaves every repair on precisely one endpoint.
    live, after = source, 0
    changed, path = [], [source]
    while True:
        step = next((e for e in events(live) if e[0]>after), None)
        if step is None:
            return path, changed
        order, peer, a, b, slot = step
        if dilute:
            a = b = 1
        before = a + delta
        require(0<=before<=2, "Invalid perturbed contact")
        old, new = repair(a,b), repair(before,b)
        difference = (new[0]-old[0],new[1]-old[1])
        require(difference in ((delta,0),(0,delta)), "Nonconserving signed response")
        changed.append((order,live,peer,slot,a,b,before,*old,*new))
        after = order
        if difference[1]:
            path.append(peer)
            live = peer


def enrolled_distance(events, source, target, upper):
    frontier, seen = {source}, {source}
    for d in range(upper+1):
        if target in frontier:
            return d
        frontier = {e[1] for a in frontier for e in events(a)} - seen
        seen.update(frontier)
    raise ValueError("Causal route missing from enrolled records")


def survey(reader, center):
    events = contacts(reader)
    sites = disk(reader,center,RADIUS)
    sources = [a for a in sites if reader(a)[1][0]==1]
    result = {"center_native_key_offset":center, "source_disk_gateway_radius":RADIUS,
              "sites_in_source_disk":len(sites), "initial_single_sources":len(sources)}
    for delta in (-1,1):
        hops, distances, confirmed, dry = Counter(), Counter(), Counter(), Counter()
        witness = None
        for source in sources:
            path, changed = trace(events,source,delta)
            length = len(path)-1
            d = enrolled_distance(events,source,path[-1],length)
            hops[length] += 1
            distances[d] += 1
            # Check if a fresh subsequent appointment measures the final station's
            # changed own load. The pair's signed post-decision already witnesses receipt.
            if length:
                last_move = max(row[0] for row in changed if row[8] != row[10])
                confirmed[d] += int(any(e[0]>last_move for e in events(path[-1])))
            plain, _ = trace(events,source,delta,dilute=True)
            dry[len(plain)-1] += 1
            if witness is None or d > witness["final_enrolled_distance"]:
                witness = {"source":source,"final_enrolled_distance":d,
                           "holder_sequence":path,"local_comparisons":changed}
        result[str(delta)] = {"transfers_histogram":dict(sorted(hops.items())),
            "final_enrolled_distance_histogram":dict(sorted(distances.items())),
            "arrived_and_remeasured_at_later_contact":dict(sorted(confirmed.items())),
            "dilute_transfers_histogram":dict(sorted(dry.items())),"longest_distance_witness":witness}
    return result


def native_control(native, level):
    specs = json.loads((RUNS/"manifest.json").read_text())["runs"]
    spec = next(s for s in specs if s["level"]==level)
    path = RUNS/spec["archive"]
    require(file_hash(path)==spec["archive_sha256"], "Whole-sphere archive differs")
    with np.load(path) as saved:
        graph, reverse, mouths = [np.ascontiguousarray(saved[k],dtype=t)
            for k,t in (("neighbors","<u4"),("reverse","u1"),("mouths","u1"))]
        config = np.full((len(graph),4),-1,dtype=np.int16)
        def replay():
            return native.run(graph,reverse,mouths,spec["seed"],config,0,-1)
        raw = replay()
        require(np.array_equal(raw,saved["primary_rows"]), "Whole-sphere baseline differs")
        def reader(a):
            return tuple(map(int,graph[a])),raw[a]
        events = contacts(reader)
        def received_z(rows):
            found = {}
            eligible = np.flatnonzero((rows[:,22]==1) & (rows[:,2]==2) & ((rows[:,34]&3)==2))
            for i in map(int,eligible):
                slot = int(rows[i,23])
                peer, back = int(graph[i,slot]), int(reverse[i,slot])
                recorded = int(rows[peer,37+back])
                require(recorded == 16+2*int(rows[i,35]&1)+int(rows[i,36]&1),
                        "Missing reciprocal weak-Z copy")
                found[i,peer] = (recorded&1)-1
            return found

        count = 0
        weak = Counter()
        original_z = received_z(raw)
        for source in map(int,np.flatnonzero(raw[:,0]==1)):
            for delta in (-1,1):
                config[source,0] = 1+delta
                actual = replay()
                config[source,0] = -1
                path, changed = trace(events,source,delta)
                predicted = raw[:,1].astype(int).copy()
                predicted[path[-1]] += delta
                require(np.array_equal(actual[:,1],predicted), "Whole-sphere terminal response differs")
                predicted_words = raw[:,4:7].copy()
                for _, a, b, slot, _, base_b, new_a, *_ in changed:
                    back = int(reverse[a,slot])
                    kind = int({new_a,base_b}=={0,2})
                    predicted_words[a,slot] = 16*kind+4*base_b+new_a
                    predicted_words[b,back] = 16*kind+4*new_a+base_b
                admitted = raw[:,4:7]>>4 != 3
                require(np.array_equal(actual[:,4:7][admitted],predicted_words[admitted]),
                        "Native enrolled comparisons disagree with response trace")
                measured_z = received_z(actual)
                shared = measured_z.keys() & original_z.keys()
                weak["retained_bookings"] += len(shared)
                weak["changed_sign_at_retained_booking"] += sum(measured_z[k]!=original_z[k] for k in shared)
                weak["added_bookings"] += len(measured_z.keys()-original_z.keys())
                weak["removed_bookings"] += len(original_z.keys()-measured_z.keys())
                count += 1
        return {"owners":len(raw),"native_paired_full_runs":count,
                "terminal_and_all_enrolled_receipt_mismatches":0,"seed":spec["seed"],
                "corrected_weak_Z_receive_comparisons":dict(weak),
                "baseline_row_sha256":spec["primary_rows_sha256"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("level13_shards", type=Path)
    parser.add_argument("level13_manifest", type=Path)
    parser.add_argument("level202_material", type=Path)
    parser.add_argument("--table", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    r202 = json.loads((RUNS/"level202-r3000/level202-central.json").read_text())
    small, used = level13_rows(args.level13_shards,args.level13_manifest,RUNS.parent.parent / "reciprocal_seam_history/coupled_v2/level13-material-identity.json")
    wide = level202_rows(args.level202_material,r202)
    with TemporaryDirectory() as temp:
        table = args.table or build_table(Path(temp))
        native = SwitchedSource(Path(temp),table)
        controls = {f"level{level}":native_control(native,level) for level in (2,3)}
    result = {"whole_sphere_native_controls":controls, "level13":survey(small,0),
              "level202":survey(lambda key: wide(np.uint64(key)),
                                int(r202["observer_native_address"])-int(r202["key_offset_base"])),
              "witness_comparison_columns":["order","holder_before","peer","slot","sham_pre_home","sham_pre_peer",
                  "intervention_pre_home","sham_post_home","sham_post_peer","intervention_post_home","intervention_post_peer"],
              "level13_shard_sha256":used, "level202_material_sha256":{
                  n:r202["inputs_sha256"][n] for n in ("neighbors.u32","rows.u8","keys.u64","core-mask.u8")}}
    encoded=json.dumps(result,indent=2)+"\n"
    if args.verify:
        require(encoded==(HERE/"results.json").read_text(),"Published response differs")
    else:
        print(encoded,end="")


if __name__ == "__main__":
    main()
