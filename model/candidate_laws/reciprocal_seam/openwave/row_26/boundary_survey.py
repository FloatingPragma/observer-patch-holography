"""Survey independent records on the four registered observer-13 entropy preparations.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
import json
from math import log
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from .regional_ranging import ARCHIVE, CENTER, EXPECTED_HASH, shape, tag_instrument

HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "boundary-survey.json"
RECORDS = HERE / "boundary-survey-records.npz"
SEAMS = ((0, 16), (1, 25))
WORDS = list(product((0, 1), repeat=2))


def new_records(work, tables):
    from ...experiments.neutral_current.native_preparation import NativePreparation, build_table
    from ...particles.source_intervention import journals

    cards = tables or build_table(work)
    with np.load(ARCHIVE, allow_pickle=False) as saved:
        native = NativePreparation(work, cards, level=int(saved["level"]), seed=int(saved["seed"]), release="20261201-coupled-v2")
        if sha256(ARCHIVE.read_bytes()).hexdigest() != EXPECTED_HASH:
            raise ValueError("Registered release changed")
        if not np.array_equal(saved["primary_rows"], native.untreated):
            raise ValueError("Native material baseline differs from release")
        exe = work / "scheduled"
        subprocess.run(["c++", "-std=c++17", "-O3", ARCHIVE.parent / "scheduled.cpp", "-o", exe], check=True)
        baseline, _ = journals(native, native.untreated, exe, work)
        if not np.array_equal(baseline, saved["first_receipts"]):
            raise ValueError("Native journal baseline differs from release")
    rows, receipts, commits = [], [], []
    for bits in WORDS:
        setting = {i:(v,-1,-1,-1) for (a,b), bit in zip(SEAMS,bits,strict=True)
                   for i,v in ((a,2*bit),(b,2-2*bit))}
        material = native.run(setting)
        history, count = journals(native, material, exe, work)
        rows.append(material)
        receipts.append(history)
        commits.append(count)
    return dict(rows=np.array(rows), receipts=np.array(receipts), graph=native.graph,
                reverse=native.reverse, commits=np.array(commits))


def mixed_distance(values):
    """Total variation between (.25,.25,.25,.25) and (.375,.125,.125,.375)."""
    changes = Counter()
    for value, difference in zip(values, (2,-2,-2,2),strict=True):
        changes[value] += difference
    return sum(abs(x) for x in changes.values())/32


def metrics(vector):
    values = list(map(int, vector))
    return {"values_00_01_10_11": values, "fair_mean": sum(values)/4,
            "three_quarters_mean": (3*values[0]+values[1]+values[2]+3*values[3])/8,
            "total_variation": mixed_distance(values)}


def tetrahedron_hands(graph, reference, all_hands):
    closed,_ = tag_instrument(graph, reference)
    radii = {i:t/2 for i in range(len(graph)) if i != CENTER and (t := closed((i,))) is not None}
    lengths = {}
    for a,b in combinations(sorted(radii), 2):
        forward = closed((a,b))
        if forward is not None and forward == closed((b,a)):
            lengths[a,b] = forward-radii[a]-radii[b]
    panels = []
    for endpoints in combinations(sorted(radii), 3):
        pairs = list(combinations(endpoints,2))
        if any(p not in lengths for p in pairs):
            continue
        geometry = shape([radii[i] for i in endpoints], [lengths[p] for p in pairs])
        if geometry:
            addresses = [CENTER,*endpoints]
            panels.append({"vertices":addresses, "four_arm_booked_hands":[i for i in addresses if i in all_hands]})
    return panels


def summarize(bundle):
    rows, receipts, graph, reverse = (bundle[k] for k in ("rows","receipts","graph","reverse"))
    with np.load(ARCHIVE, allow_pickle=False) as archive:
        base = archive["first_receipts"]
        if not np.array_equal(graph,archive["neighbors"]) or not np.array_equal(reverse,archive["reverse"]):
            raise ValueError("Boundary network differs from registered release")
    if np.any((receipts & 0xfff3) != (base & 0xfff3)) or np.any(bundle["commits"] != 898):
        raise ValueError("The four histories differ from the registered itinerary")
    source_ids = {i for s in SEAMS for i in s}
    others = sorted(set(range(len(graph)))-source_ids-{CENTER})
    for k,bits in enumerate(WORDS):
        reads = (receipts[k]>>2) & 3
        if not np.array_equal(reads,np.broadcast_to(rows[k,:,0],reads.shape)):
            raise ValueError("The source report did not verify at each receiver")
        for (a,b),bit in zip(SEAMS,bits,strict=True):
            if tuple(map(int,reads[CENTER,[a,b]])) != (2*bit,2-2*bit):
                raise ValueError("The receiver has the wrong orientation")
    channels = {"complete_local_material": slice(0,48), "reciprocal_seam_words":slice(4,7),
                "settled_stock_and_partner":slice(1,4), "terminal_booking":slice(22,23),
                "terminal_setting_and_outputs":slice(22,47), "staged_hand":slice(33,34),
                "reciprocal_terminal_copies":slice(37,40)}
    results = {}
    for name, idx in channels.items():
        varying, joint = [], []
        for i in others:
            words = [bytes(r[i,idx]) for r in rows]
            if len(set(words)) > 1:
                varying.append(i)
            tv = mixed_distance(words)
            if tv:
                joint.append({"observer":i,"total_variation":tv})
        results[name] = {"any_word_dependence":varying,"distribution_changes_at_fixed_marginals":joint}

    # Native copies corroborate the binary formation event at two endpoints.
    strict = np.any(rows[:,:,4:7]>>4 == 1, axis=2)
    participants = {}
    for k,row in enumerate(rows):
        for i in np.flatnonzero(strict[k]):
            slots = np.flatnonzero(row[i,4:7]>>4 == 1)
            if len(slots) != 1 or row[i,2] != 2 or row[i,3] != slots[0]:
                raise ValueError("Local terminal stock does not corroborate the agreed strict service")
            slot = int(slots[0]); peer=int(graph[i,slot]); back=int(reverse[i,slot])
            if {int(row[i,4+slot]), int(row[peer,4+back])} != {18,24}:
                raise ValueError("Strict direction lacks a matching reciprocal receipt")
            participants[k,int(i)] = {int(i),peer}
    pairs = []
    for a,b in combinations(others,2):
        if any(participants.get((k,a),set()) & participants.get((k,b),set()) for k in range(4)):
            continue
        joint = strict[:,a] & strict[:,b]
        delta = metrics(joint)
        if delta["fair_mean"] != delta["three_quarters_mean"]:
            pairs.append({"observers":[a,b], "recorded_enrolled_hops":int(base[a,b]>>4),
                          "individual_strict_00_01_10_11":[strict[:,a].astype(int).tolist(),
                                                           strict[:,b].astype(int).tolist()],
                          "coincidence":delta,
                          "strict_partners_00_01_10_11":[[next(iter(participants[k,i]-{i}))
                                 if (k,i) in participants else None for i in (a,b)] for k in range(4)]})

    graph_cuts = []
    d=base[CENTER] >> 4
    arcs=[(i,s,int(j)) for i,neighbours in enumerate(graph) for s,j in enumerate(neighbours)]
    for k in range(int(d.max())):
        inside=d<=k
        # One two-ended copy per enrolled undirected crossing; each booking is counted at its source.
        cut=[(i,s,j) for i,s,j in arcs if i<j and inside[i]!=inside[j]]
        observations={field:[] for field in ("mutual_seam_count","strict_crossing_count",
                    "signed_outward_units","booked_signal_crossings","inside_settled_load",
                    "inside_strict_endpoint_count","inside_bookings")}
        for row in rows:
            enrolled=strict_writes=net=booked_crossings=0
            for i,s,j in cut:
                v,t=int(row[i,4+s]),int(reverse[i,s])
                w=int(row[j,4+t])
                if (v&3)!=(w>>2&3) or (w&3)!=(v>>2&3) or v>>4 != w>>4:
                    raise ValueError("Boundary seam observations differ")
                enrolled += v>>4 != 3
                if v>>4==1:
                    strict_writes+=1
                    net+=int(1 if v&3==2 else -1)*(1 if inside[i] else -1)
                for source,slot,receiver,back in ((i,s,j,t),(j,t,i,s)):
                    if row[source,22]==1 and row[source,23]==slot:
                        if row[receiver,37+back]==255:
                            raise ValueError("Booked boundary signal lacks its receiver copy")
                        booked_crossings+=1
            counts=(enrolled,strict_writes,net,booked_crossings,int(row[inside,1].sum()),
                    int((row[inside,2]==2).sum()),int((row[inside,22]==1).sum()))
            for values,value in zip(observations.values(), counts,strict=True):
                values.append(int(value))
        graph_cuts.append({"radius_in_journal_hops":k, "inside_observers":int(inside.sum()),
                           "counts":{f:metrics(v) for f,v in observations.items()}})
    all_hands=set(map(int,np.flatnonzero(np.all(rows[:,:,22]==1,axis=0))))
    if any(not np.all(rows[:,i,23:31]==rows[0,i,23:31]) or not np.all(rows[:,i,40:44]==rows[0,i,40:44])
           for i in all_hands):
        raise ValueError("A common booked hand changes setting or exposure")
    tetra=tetrahedron_hands(graph, base, all_hands)
    times=np.ascontiguousarray(rows[:,:,40:44]).view("<u2").reshape(4,len(graph),2)
    global_counts = {
        "total_prepared_load": metrics(rows[:,:,0].sum(axis=1)),
        "total_settled_load": metrics(rows[:,:,1].sum(axis=1)),
        "strict_two_ended_services": metrics(strict.sum(axis=1)//2),
        "booked_terminals": metrics((rows[:,:,22]==1).sum(axis=1)),
        "total_booked_outbound_exposure": metrics([int(t[r[:,22]==1,0].sum()) for r,t in zip(rows,times,strict=True)]),
        "total_booked_return_exposure": metrics([int(t[r[:,22]==1,1].sum()) for r,t in zip(rows,times,strict=True)])}
    service_count = np.array(global_counts["strict_two_ended_services"]["values_00_01_10_11"])
    service_covariances = {}
    for field in ("booked_terminals", "total_booked_outbound_exposure", "total_booked_return_exposure"):
        other_count = np.array(global_counts[field]["values_00_01_10_11"])
        records = {}
        for portfolio, weights in (("fair",np.array([4,4,4,4])/16),
                                   ("three_quarters",np.array([6,2,2,6])/16)):
            records[portfolio] = float(weights @ (service_count*other_count)
                                       - (weights@service_count)*(weights@other_count))
        service_covariances[field] = records
    return {"law":"Reciprocal Seam v3", "sphere_level":1,"observers":len(graph),"seed":2026120113,
            "reader":CENTER,"seams":list(map(list,SEAMS)),"word_order":["00","01","10","11"],
            "archive_sha256":EXPECTED_HASH,"material_sha256_00_01_10_11":[sha256(r.tobytes()).hexdigest() for r in rows],
            "journals_sha256_00_01_10_11":[sha256(h.tobytes()).hexdigest() for h in receipts],
            "outside_sites_and_reader":len(others),"readout_census":results,
            "observer_3_native_seam_peers":graph[3].tolist(),"observer_3_seam_words":rows[:,3,4:7].tolist(),
            "disjoint_exterior_strict_coincidences_with_moving_mean":pairs,
            "joint_entropy_drop_nats":log(4)+(0.75*log(0.375)+0.25*log(0.125)),
            "common_booked_hands":sorted(all_hands),
            "changed_common_quadrature_words":sorted(i for i in all_hands if len(set(rows[:,i,33]))>1),
            "regional_optical_tetrahedra_and_matched_native_hands":tetra,
            "receiver_boundaries":graph_cuts,"whole_sphere_records":global_counts,
            "covariance_with_strict_service_count":service_covariances}


if __name__ == "__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--tables",type=Path)
    parser.add_argument("--audit",action="store_true",help="Read deposited records without building production tables")
    parser.add_argument("--verify",action="store_true",help="Check a fresh native regeneration against the deposit")
    args=parser.parse_args()
    if args.audit:
        with np.load(RECORDS,allow_pickle=False) as raw:
            records={k:raw[k] for k in raw}
    else:
        with TemporaryDirectory() as tmp:
            records=new_records(Path(tmp),args.tables)
    result=summarize(records)
    if args.verify or args.audit:
        if result != json.loads(OUTPUT.read_text()):
            raise SystemExit("Boundary records differ from deposited statistics")
        if args.verify and not args.audit:
            with np.load(RECORDS,allow_pickle=False) as raw:
                if set(records)!=set(raw.files) or any(not np.array_equal(a,raw[k]) for k,a in records.items()):
                    raise SystemExit("Fresh native observations differ from deposited arrays")
        print("Verified the exterior detector census, disjoint formations, shell counts and clock bookings.")
    else:
        np.savez_compressed(RECORDS,**records)
        OUTPUT.write_text(json.dumps(result,indent=2)+"\n")
    print(result["readout_census"], result["disjoint_exterior_strict_coincidences_with_moving_mean"])
