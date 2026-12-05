"""Count the closed causal interval of observer 0 from actual supplying records."""

import argparse
from fractions import Fraction
from hashlib import file_digest, sha256
import json
from math import comb
from pathlib import Path

import numpy as np

from .....engine import native_inputs
from .....experiments.causal_order import versioned_repair
from .observer_reach import ABSENT, ARCHIVE, MANIFESTS, RECEIVER, RELEASE, require


HERE = Path(__file__).resolve().parent


def read_registered(archive, level):
    run = f"level{level}"
    raw = (archive/run/"manifest.json").read_bytes()
    expected = MANIFESTS[level-1]
    require(sha256(raw).hexdigest()==expected,"Changed active manifest")
    m = json.loads(raw)
    count = 20*4**level
    require(m["run"]==run and m["release"]==RELEASE
            and m["closure_certified"] is True and m["owners"]==m["reporting_owners"]==count,
            "Only complete closed electric journals are admitted")
    path = m["journal"]
    journal_sha = m["files"][path]["sha256"]
    with (archive/path).open("rb") as f:
        require(file_digest(f,"sha256").hexdigest()==journal_sha,"Changed native journal archive")
        f.seek(0)
        with np.load(f,allow_pickle=False) as data:
            require(int(data["level"])==level and int(data["seed"])==m["seed"],"Wrong complete sphere")
            ports,loads = native_inputs(data["neighbors"],data["reverse"],data["primary_rows"])
            words = data["first_receipts"]
    require(words.shape==(count,count) and words.dtype==np.uint16,"Wrong raw journal word format")
    return ports,loads,words,expected,journal_sha


def credited_parents(ports, loads, words):
    last = [max(int(word)>>4 for word in row if word!=ABSENT) for row in words]
    prior = {(a,v):({(a,v-1)} if v else set()) for a,k in enumerate(last) for v in range(k+1)}
    for owner, ws in enumerate(words):
        peer = dict(ports[owner])
        for a, word in enumerate(map(int,ws)):
            if word==ABSENT:
                continue
            v, x, slot = word>>4, word>>2&3, word&3
            require(x==loads[a],"First receipt load does not match the source")
            if not v:
                require(a==owner and slot==3,"Bad home record ID")
                continue
            b = peer[slot]
            old = int(words[b,a])
            require(old!=ABSENT and old>>4==v-1 and (old>>2&3)==x,"Missing credited prior record")
            prior[owner,v].add((b,v-1))
    return last,prior


def compare_with_literal_kernel(ports, loads, words, parents, last):
    histories,_,_=versioned_repair.run(ports,loads,"descending",reference_digest=False)
    seen=np.full_like(words,ABSENT)
    for owner, journal in enumerate(histories):
        require(len(journal)==last[owner]+1,"Kernel seal has different productive versions")
        seen[owner,owner]=loads[owner]*4+3
        for v,snapshot in enumerate(journal[1:],1):
            p = {(owner,v-1)}
            for slot,peer,k,mask in snapshot.deliveries:
                p.add((peer,k))
                for origin in versioned_repair.indices(mask):
                    require(seen[owner,origin]==ABSENT,"Origin was counted twice")
                    seen[owner,origin]=16*v+4*versioned_repair.read(snapshot,origin)+slot
            require(p==parents[owner,v],"Kernel receipt parents differ from the archive")
    require(np.array_equal(seen,words),"Complete actual version or supplier words differ")


def all_consultations(ports, last):
    # Follow every previous enrolled snapshot consult, including the
    # terminal copy available when that peer has already sealed.
    return {(a,v):({(a,v-1)} | {(b,min(v-1,last[b])) for _,b in ports[a]} if v else set())
            for a,k in enumerate(last) for v in range(k+1)}


def mask_indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


def count(prior, limit):
    nodes = sorted(prior,key=lambda y:(y[1],y[0]))
    mapping = {y:i for i,y in enumerate(nodes)}
    past = []
    for i,y in enumerate(nodes):
        mask = 1<<i
        for p in prior[y]:
            j = mapping[p]
            require(j<i,"Journal edges must precede their receivers")
            mask |= past[j]
        past.append(mask)
    bottom = 1<<mapping[RECEIVER,0]
    future = sum(1<<i for i,mask in enumerate(past) if mask&bottom)
    rows=[]
    prev,pp,nold=0,0,None
    for v in range(limit+1):
        p = past[mapping[RECEIVER,v]]
        d = p & future
        n = d.bit_count()
        pn = p.bit_count()
        require(prev & ~d==0 and pp & ~p==0,"Did not get nested receiver intervals")
        pairs = sum((d & past[i]).bit_count()-1 for i in mask_indices(d))
        denom = comb(n-2,2) if n>3 else 0
        rows.append({"receiver_version":v,"closed_interval_events":n,
                     "growth_since_prior_tick": None if v==0 else n-nold,
                     "inclusive_causal_past_events":pn,
                     "strict_ordered_pairs_inside_closed_interval":pairs,
                     "strict_interior_fraction":str(Fraction(pairs-2*(n-2)-1,denom)) if denom else None})
        prev,pp,nold=d,p,n
    return rows


def measure(archive,level):
    ports,loads,words,manifest_sha,journal_sha=read_registered(archive,level)
    last,prior=credited_parents(ports,loads,words)
    compare_with_literal_kernel(ports,loads,words,prior,last)
    consult=all_consultations(ports,last)
    require(all(parents<=consult[e] for e,parents in prior.items()),
            "Broader consultation graph must contain the credited graph")
    k=last[RECEIVER]
    main,wide=count(prior,k),count(consult,k)
    for x,y in zip(main,wide,strict=True):
        require(x["closed_interval_events"]<=y["closed_interval_events"],"Narrower graph grew larger")
    def stats(rows):
        peak=max(x["growth_since_prior_tick"] for x in rows[1:])
        return {"mean_new_events_per_local_tick":str(Fraction(rows[-1]["closed_interval_events"]-1,k)),
                "peak_new_events_per_local_tick":peak,
                "receiver_versions_reaching_peak":[x["receiver_version"] for x in rows if x["growth_since_prior_tick"]==peak],
                "growth":rows}
    return {"level":level,"owner_count":len(ports),"observer_offset":RECEIVER,
            "manifest_sha256":manifest_sha,"journal_sha256":journal_sha,
            "actual_native_events_reproduced":len(prior),
            "last_productive_observer_tick":k,
            "credited_parents":stats(main),"all_consultations_control":stats(wide)}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,default=ARCHIVE)
    p.add_argument("--verify",action="store_true")
    args=p.parse_args()
    result={"release":RELEASE,
            "anchor":"Observer 0's own home record, no simultaneous start assumed.",
            "ticks":"One productive observer 0 interval is stipulated as one t_P for reporting. No time assignment to remote version labels.",
            "interval":"Inclusive past of each named observer-0 tip intersected with inclusive future of its home event.",
            "scope":"Native versioned causal order. A 3+1D embedding and event density are not established by these counts.",
            "runs":[measure(args.archive,i) for i in (1,2)]}
    out=json.dumps(result,indent=2)+"\n"
    if args.verify:
        require(out==(HERE/"causal-growth.json").read_text(),"Changed causal-growth receipt")
        print("Verified complete native journals and observer-0 causal growth on Levels 1 and 2")
    else:
        print(out,end="")


if __name__=="__main__":
    main()
