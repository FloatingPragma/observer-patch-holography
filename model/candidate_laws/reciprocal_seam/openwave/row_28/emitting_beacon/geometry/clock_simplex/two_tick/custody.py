"""Trace the native endpoints of the held clock arm without timing the relay."""

import argparse
from collections import deque
from hashlib import file_digest, sha256
import json
from pathlib import Path

import numpy as np

from ....access.causal_growth import (
    ABSENT, ARCHIVE, RELEASE, all_consultations, compare_with_literal_kernel,
    credited_parents, read_registered, require,
)


HERE = Path(__file__).resolve().parent
START, STOP = (8, 2), (1, 6)
TRACK = (START, (4, 3), (0, 4), (3, 5), STOP)
READERS = (0, 4)
OUT = HERE / "custody.json"


def exact_paths(parents, start, stop):
    if start == stop:
        yield (start,)
    elif stop[1] > start[1]:
        for p in sorted(parents[stop]):
            for prefix in exact_paths(parents, start, p):
                yield (*prefix, stop)


def first_reach(parents, start, receiver, hold=None, gated=None):
    """Commission one extra copied tag, not a clock or an archived new fact."""
    tagged = {}
    for e in sorted(parents, key=lambda r:(r[1], r[0])):
        if e == start:
            tagged[e] = (start,)
            continue
        for p in sorted(parents[e]):
            if p not in tagged or (p,e) == gated:
                continue
            if hold and p[0] == hold[0] and e[0] != p[0] and p[1] < hold[1]:
                continue
            tagged[e] = (*tagged[p],e)
            break
    first = min(e for e in tagged if e[0] == receiver)
    return tagged[first]


def ancestors(parents, e):
    past, todo = {e}, [e]
    while todo:
        add = parents[todo.pop()]-past
        past.update(add)
        todo.extend(sorted(add))
    return past


def graph_hops(ports, a, b):
    distances, todo = {a:0}, deque([a])
    while todo:
        x = todo.popleft()
        for _, y in ports[x]:
            if y not in distances:
                distances[y] = distances[x]+1
                todo.append(y)
    return distances[b]


def material(archive, digest):
    m = json.loads((archive/"level1"/"manifest.json").read_bytes())
    with (archive/m["journal"]).open("rb") as f:
        require(file_digest(f,"sha256").hexdigest()==digest,"Changed archive identity")
        f.seek(0)
        with np.load(f,allow_pickle=False) as z:
            return z["primary_rows"], z["electric"], z["neighbors"], z["reverse"]


def report(archive):
    ports,loads,words,manifest,digest=read_registered(archive,1)
    last,credited=credited_parents(ports,loads,words)
    compare_with_literal_kernel(ports,loads,words,credited,last)
    consulted=all_consultations(ports,last)
    arm_raw=(HERE.parent/"held-arm.json").read_bytes()
    arm=json.loads(arm_raw)
    require(arm["manifest_sha256"]==manifest and arm["journal_sha256"]==digest,
            "Different release from the frozen hypotheses")
    require(arm["named_start_and_stop_events"]==[list(START),list(STOP)],
            "Different held target")
    rows,electric,geometry,reverse=material(archive,digest)
    require(STOP[0] not in dict(ports[START[0]]).values(),"Direct booked seam unexpectedly exists")
    hops=graph_hops(ports,START[0],STOP[0])
    require(hops==4,"Changed enrolled graph distance")

    checks={}
    for r in READERS:
        tip=(r,last[r])
        past=ancestors(credited,tip)
        marks = [e for e in TRACK if e in past and (r,0) in ancestors(credited,e)]
        require(tuple(marks)==TRACK,"The readers do not agree on the whole path")
        checks[str(r)]={"local_tip":tip,"path_records_in_closed_interval":marks}
    witnessed=[]
    for x,y in zip(TRACK,TRACK[1:]):
        sender,receiver=x[0],y[0]
        slot=next(i for i,b in ports[receiver] if b==sender)
        rev=int(reverse[receiver,slot])
        require(int(geometry[sender,rev])==receiver and int(reverse[sender,rev])==slot,
                "Supplier seam is not reciprocal")
        copied=[]
        for origin, w in enumerate(map(int,words[receiver])):
            if w!=ABSENT and w>>4==y[1] and w&3==slot:
                old=int(words[sender,origin])
                load=w>>2&3
                require(old!=ABSENT and old>>4==x[1] and old>>2&3==load,
                        "Tagged owner lacks the cited prior reading")
                copied.append((origin,load))
        pair=[int(electric[sender,rev]),int(electric[receiver,slot])]
        require(pair[0]==-pair[1] and pair[0]!=-128,"Lost reciprocal electric reading")
        witnessed.append({"sender_record":x,"recipient_record":y,"sender_slot":rev,
                          "recipient_slot":slot,"copied_origins_and_loads":copied,
                          "primary_electric_by_end":pair})
    require(all((10,2) in w["copied_origins_and_loads"] for w in witnessed),
            "No single origin can be followed across every relay")
    hands={}
    for a,v in TRACK:
        row=rows[a]
        require(int(row[22])!=1 and all(x==255 for x in row[31:44]),
                "A path owner has archived terminal hand data")
        hands[str(a)]={"terminal_status_byte":int(row[22]),
                       "terminal_hand_spectral_and_timing_fields_present":False}

    policies={}
    for name,g in (("credited",credited),("all_consultations",consulted)):
        require(list(exact_paths(g,START,STOP))==[TRACK],"More than one held route")
        regular=first_reach(g,START,STOP[0])
        held=first_reach(g,START,STOP[0],hold=(4,4))
        reverse_path=first_reach(g,(1,2),8)
        gates=[]
        for edge in zip(TRACK,TRACK[1:]):
            curve=first_reach(g,START,STOP[0],gated=edge)
            require(curve[-1]==(1,7),"Relay gate control disagrees")
            gates.append({"remove_exact_tag_delivery":edge,"first_possible_tag_receipt":curve[-1]})
        require(regular==TRACK and held==((8,2),(4,3),(4,4),(0,5),(3,6),(1,7))
                and reverse_path==((1,2),(3,3),(0,4),(4,5),(8,6)),
                "Unexpected release, delay, or reverse protocol")
        policies[name]={"unguarded_route":regular,"hold_until_observer_4_version_4":held,
                        "reverse_source_2_to_receiver_6":reverse_path,"one_edge_gate_controls":gates}
    return {"scope":"Actual credited Level 1 deliveries and commissioned copies on the resulting fixed graph, "
                    "not elapsed time on a carried clock or evidence of free transit.",
            "release":RELEASE,"manifest_sha256":manifest,"journal_sha256": digest,
            "frozen_arm_sha256":sha256(arm_raw).hexdigest(),"literal_kernel_events_verified":len(credited),
            "minimum_enrolled_hops":hops,"comparison_readers":checks,"unique_book_custody_path":TRACK,
            "witnessed_deliveries":witnessed,"named_route_terminal_hand_archive":hands,
            "report_only_delay_and_reverse_controls":policies,"held_proper_tick_reading":None}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,default=ARCHIVE)
    p.add_argument("--verify",action="store_true")
    args=p.parse_args()
    out=json.dumps(report(args.archive),indent=2)+"\n"
    if args.verify:
        require(out==OUT.read_text(),"Held arm custody receipt changed")
        print("Verified unique held-arm lineage, both shared histories and booked-graph controls")
    else:
        print(out,end="")


if __name__ == "__main__":
    main()
