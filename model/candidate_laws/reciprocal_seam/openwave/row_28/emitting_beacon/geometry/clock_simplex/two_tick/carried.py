"""Put a commissioned native orbital hand through the exact held-arm wiring."""

import argparse
from collections import deque
from hashlib import sha256
from itertools import combinations, pairwise
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from model.executable_model.carrier import CELL_SEAMS
from model.candidate_laws.reciprocal_seam.openwave.row_21.signal_order.clock_signal import (
    Banks, SHOTS, clock_basis, elapsed_interval, evolve, hold, transport,
)

from .custody import ARCHIVE, TRACK, read_registered, require


HERE = Path(__file__).resolve().parent
OWNERS = tuple(a for a,_ in TRACK)
SIZE = len(OWNERS)*12
CELL = {a:{b if a==c else c for b,c in CELL_SEAMS if a in (b,c)} for a in range(12)}
TRIANGLES = tuple(q for q in combinations(range(12),3) if all(b in CELL[a] for a,b in combinations(q,2)))
FROZEN_DWELL = 2.5


def route(u,v):
    paths, todo = {u:(u,)}, deque([u])
    while todo:
        a = todo.popleft()
        if a == v:
            return list(pairwise(paths[a]))
        for b in sorted(CELL[a]-paths.keys()):
            paths[b] = (*paths[a],b)
            todo.append(b)
    raise ValueError("Disconnected internal cell chart")


def port(o,q):
    return 12*OWNERS.index(o)+q


def native_rows(archive):
    ports,_,_,manifest,digest=read_registered(archive,1)
    book_bytes=(HERE/"custody.json").read_bytes()
    book=json.loads(book_bytes)
    require(book["manifest_sha256"]==manifest and book["journal_sha256"]==digest
            and book["unique_book_custody_path"]==list(map(list,TRACK)),
            "Different archived event path")
    h = json.loads((archive/"level1"/"manifest.json").read_bytes())
    raw = (archive/h["journal"]).read_bytes()
    require(sha256(raw).hexdigest()==digest,"Changed material source")
    with np.load(archive/h["journal"],allow_pickle=False) as d:
        mouths = d["mouths"]
        neighbors = d["neighbors"]
        reverse = d["reverse"]
    links = {}
    for a,b in pairwise(OWNERS):
        i = next(i for i,v in ports[a] if v==b)
        j = int(reverse[a,i])
        require(neighbors[b,j]==a and dict(ports[b]).get(j)==a,"Unverified through-gateway itinerary")
        links[a,b] = (int(mouths[a,i]),int(mouths[b,j]))
    return links,manifest,digest,sha256(book_bytes).hexdigest()


def local_rearrange(owner,s,t):
    # Real edge swaps, not teleporting an orbital mode in the simulator.
    # Forward then backward (omitting the last edge) transposes the two
    # end stores of a path and restores every intermediate store.
    supply = dict(zip(s,range(3),strict=True))
    word = []
    for i,b in enumerate(t):
        a = next(a for a,q in supply.items() if q==i)
        path = route(a,b)
        if path:
            word.extend(([tuple(map(lambda k:port(owner,k),e))],pi)
                        for e in path+list(reversed(path[:-1])))
            other = supply.get(b)
            supply[b] = i
            if other is None:
                del supply[a]
            else:
                supply[a] = other
    require(tuple(supply[q] for q in t)==(0,1,2),"Routing lost a store label")
    return word


def triangle(mouth):
    trip = next(p for p in TRIANGLES if mouth in p)
    return mouth, *(q for q in trip if q!=mouth)


def stage(a,b,link,shutter):
    x,y=map(triangle,link)
    require(len(set(x))==len(set(y))==3,"No data triangle")
    routed,mapped=transport(tuple(port(a,k) for k in x),tuple(port(b,k) for k in y))
    if shutter:
        routed=[(list(pair for pair in bonds if pair[0]//12==pair[1]//12),t)
                for bonds,t in routed]
    inv=tuple(k%12 for k in mapped)
    return local_rearrange(a,TRIANGLES[0],x)+routed+local_rearrange(b,inv,TRIANGLES[0])


def exact_swap_control(links):
    # All layers used in the run are disjoint (or singleton) pi
    # pulses. The two one-stock energies on an active edge are 8,9,
    # so the exact action at pi is an unsigned swap.
    label = list(range(SIZE))
    endpoints=[]
    for a,b in pairwise(OWNERS):
        for bonds,t in stage(a,b,links[a,b],False):
            require(t==pi and len({u for e in bonds for u in e})==2*len(bonds),
                    "Layer does not implement disjoint exact swaps")
            for i,j in bonds:
                if i//12==j//12:
                    require((j%12) in CELL[i%12],"Invented material port edge")
                else:
                    require((i,j)==(port(a,links[a,b][0]),port(b,links[a,b][1])),
                            "Invented inter-observer gate")
                label[i],label[j]=label[j],label[i]
        here=[label[port(b,q)] for q in TRIANGLES[0]]
        wanted=[port(OWNERS[0],q) for q in TRIANGLES[0]]
        require(here==wanted,"At the named station the carried labels differ")
        endpoints.append(here)
    return endpoints


def run_arm(links,banks,key,mode):
    output=[]
    readings=[]
    home = [port(OWNERS[0],k) for k in TRIANGLES[0]]
    arrived = [port(OWNERS[-1],k) for k in TRIANGLES[0]]
    for layout in ("triangle","path"):
        edges,g,e,gap = clock_basis(layout)
        x=np.zeros(SIZE,complex)
        if mode!="blank":
            x[home]=(g+e)/sqrt(2)
        if mode.startswith("stationary"):
            w=[hold(home,edges,1.5 if mode.endswith("low") else FROZEN_DWELL)]
            read_port=home
        else:
            read_port=arrived
            w=[]
            for a,b in pairwise(OWNERS):
                w.extend(stage(a,b,links[a,b],mode=="shutter" and (a,b)==(0,3)))
                if b==4 and mode in ("parked_wait","active_wait"):
                    here=[port(b,k) for k in TRIANGLES[0]]
                    w.append(hold(here,edges,FROZEN_DWELL) if mode=="active_wait" else ([],FROZEN_DWELL))
        for bonds,duration in w:
            x=evolve(x,bonds,duration)
        hand=x[read_port]
        detected=float(np.vdot(hand,hand).real)
        no_hand=mode in ("blank","shutter")
        require(abs(detected-(0 if no_hand else 1))<1e-10,"Unexpected orbital receipt")
        bright=banks.clicks(f"L1/two-tick/{key}/{layout}/presence",detected)
        require(bright==(0 if no_hand else SHOTS),"Receipt population not resolved")
        counts=None
        if not no_hand:
            counts=[banks.clicks(f"L1/two-tick/{key}/{layout}/{axis}",float(abs(np.vdot(probe,hand))**2))
                    for axis,probe in (("x",(g+e)/sqrt(2)),("y",(g-1j*e)/sqrt(2)))]
            readings.append((gap,counts))
        output.append({"shape":layout,"arrival_stock_count":bright,
                       "presence_and_analyzer_shots":SHOTS, "analyzer_xy_counts":counts})
    elapsed=elapsed_interval(readings) if readings else None
    if elapsed is not None:
        expected={"stationary_low":1.5,"stationary_high":2.5,
                  "no_wait":0,"parked_wait":0,"active_wait":2.5}[mode]
        require(elapsed[0] <= expected*10**6 <= elapsed[1], "Wrong measured orbital clock control")
        require(elapsed[1]<2*10**6 if expected<2 else elapsed[0]>2*10**6,
                "Known below/above-threshold exposure is not resolved")
    return {"banks":output,"decoded_exposure_in_millionths":elapsed,
            "second_booked_exposure_tick_before_read": None if elapsed is None else elapsed[0]>2*10**6}


def report(archive):
    links,manifest,journal,book=native_rows(archive)
    exact=exact_swap_control(links)
    modes=("stationary_low","stationary_high","no_wait","parked_wait","active_wait","blank","shutter")
    banks=Banks()
    arms={m:run_arm(links,banks,m,m) for m in modes}
    return {"scope":"Commissioned neutral orbital hand on authentic gates of a fixed Level 1 relay. "
                    "The free trajectory and proper elapsed time between the held archive records are unmeasured.",
            "release":"20261203-electric-seams-v1","manifest_sha256":manifest,"journal_sha256":journal,
            "custody_receipt_sha256":book,"route_owner_and_local_record_labels":TRACK,
            "gateway_mouths_by_named_direction":[[a,b,*links[a,b]] for a,b in pairwise(OWNERS)],
            "exact_same_stock_label_storage_by_hop":exact,
            "instrument_note":"Elapsed unit is booked exchange exposure, not Planck time. "
                              "The ordinary free-in-flight hand is not part of this apparatus.",
            "subroutine_and_controls":arms}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,default=ARCHIVE)
    p.add_argument("--verify",action="store_true")
    a=p.parse_args()
    text=json.dumps(report(a.archive),indent=2)+"\n"
    if a.verify:
        require(text==(HERE/"carried-relay.json").read_text(),"Different carried relay receipt")
        print("Verified exact Level 1 transport and second-exposure-tick controls")
    else:
        print(text,end="")


if __name__=="__main__":
    main()
