"""Forecast exterior clearances from gross incoming boundary tickets by recipient."""
import argparse
from collections import Counter, deque
from itertools import combinations, product
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from verify import counts


def enrolled_cuts(sites, pairs):
    centre = pairs[0][0]
    roster = {h for pair in pairs for h in pair}
    # Address order breaks ties in shortest paths before any source exposure.
    paths = {centre:(centre,)}
    queue = deque([centre])
    while queue:
        h = queue.popleft()
        for v in sorted(sites[h]["near"]):
            if v in sites and v not in paths:
                paths[v] = (*paths[h],v)
                queue.append(v)
    if not roster <= paths.keys():
        raise ValueError("A source is unreachable from the chosen centre")
    radius = max(len(paths[h])-1 for h in roster)
    return {"roster":roster, "connected":set().union(*(paths[h] for h in roster)),
            "enclosingBall":{h for h,path in paths.items() if len(path)<=radius+1}}, radius


def influx(book, sites, region):
    """Read the gross crossings only, at their named exterior receiving endpoints."""
    deliveries = Counter()
    for home,word in book["words"].items():
        h=int(home)
        if h in region:
            continue
        for event in bytes.fromhex(word):
            op=event%8
            if op>=3 and sites[h]["priority"][op-3] in region:
                deliveries[h]+=1
    return deliveries


def predict(sites, outside, receipts):
    """Run outside registers, returning all payments back into the interior to a sink."""
    available = Counter(receipts)
    queue=deque(sorted(receipts))
    outgoing=Counter()
    incoming=Counter(receipts)
    while queue:
        h=queue.popleft()
        units=available.pop(h,0)
        if not units:
            continue
        hand=(sites[h]["hand"]+sum(outgoing[h,j] for j in range(3)))%3
        rounds, remainder=divmod(units,3)
        for j,v in enumerate(sites[h]["near"]):
            n=rounds+int((j-hand)%3 < remainder)
            if n:
                outgoing[h,j]+=n
                if v in outside:
                    if not available[v]:
                        queue.append(v)
                    available[v]+=n
                    incoming[v]+=n
    return outgoing,incoming


def forecast_probe(book,sites,outside,tx,rx):
    observed=book["probe"]
    if observed is None or observed["home"] not in outside:
        return None
    h=observed["home"]
    visits=sum(tx[h,j] for j in range(3))
    j=(sites[h]["hand"]+visits)%3
    v=sites[h]["near"][j]
    ordinal=sites[h]["sent"][j]+tx[h,j]+1
    clock=sites[h]["credit"]+rx[h]
    entry=sites[h]["debit"]+visits+clock+1
    assert [j,v,ordinal,clock,entry]==[observed[k] for k in ("side","payee","ordinal","credit","entry")]
    arrival=None
    if v in outside:
        arrival=sites[v]["credit"]+rx[v]+1
        assert observed["receipt"][:3]==[v,arrival,arrival+sites[v]["debit"]+sum(tx[v,k] for k in range(3))]
    return [h,clock,j,ordinal,v,arrival]


def example(rows, sites, sink, require_probe=False):
    """Prefer matching total gross arrivals; retain the first pair in address order."""
    for same_gross in (True,False):
        for left,right in combinations(rows,2):
            mask,p,out,probe=left
            other,q,out2,probe2=right
            if same_gross and sum(p.values())!=sum(q.values()):
                continue
            if require_probe and not (probe and probe2 and probe[4]!=probe2[4]):
                continue
            changed=sorted(k for k in out.keys()|out2.keys() if out[k]!=out2[k]
                           and sites[k[0]]["near"][k[1]]!=sink)
            if not changed:
                continue
            h,j=changed[0]
            v=sites[h]["near"][j]
            return {"masks":[mask,other],"gross":[sum(p.values()),sum(q.values())],
                    "changedRecipientCounts":[[k,p[k],q[k]] for k in sorted(p.keys()|q.keys()) if p[k]!=q[k]],
                    "workingTicket":{"payer":h,"side":j,"payee":v,"count":[out[h,j],out2[h,j]],
                                     "firstChangedOrdinal":sites[h]["sent"][j]+min(out[h,j],out2[h,j])+1},
                    "freshProbes":[probe,probe2]}
    return None


def scan(level,seed):
    path=HERE.parent/f"books-{level}-{seed}.json.gz"
    data=json.loads(gzip.decompress(path.read_bytes()))
    sites={int(k):v for k,v in data["sites"].items()}
    pairs=data["sourcePairs"]
    cuts,radius=enrolled_cuts(sites,pairs)
    output={"ballRadius":radius,"cuts":{}}
    for name,region in cuts.items():
        outside=set(sites)-region
        output["cuts"][name]={"interior":len(region),"exterior":len(outside),
                              "interiorTerminalDoors":sum(row["near"].count(data["sink"]) for h,row in sites.items() if h in region)}
    for mode in ("location","present"):
        retained={k:[] for k in cuts}
        for mask in range(16):
            book=data["modes"][mode]["runs"][str(mask)]
            funded=([pair[1 if mask&(1<<i) else 0] for i,pair in enumerate(pairs)] if mode=="location"
                    else [pair[0] for i,pair in enumerate(pairs) if mask&(1<<i)])
            observed=counts(book,sites,funded,data["sink"])
            for name,region in cuts.items():
                outside=set(sites)-region
                assert set(funded)<=region
                receipts=influx(book,sites,region)
                cross=Counter()
                for (h,j),n in observed.items():
                    v=sites[h]["near"][j]
                    if h in region and v in outside:
                        cross[v]+=n
                assert cross==receipts
                tx,rx=predict(sites,outside,receipts)
                assert tx == {k:n for k,n in observed.items() if k[0] in outside}
                # Invert the forecast using only exterior-issued tickets. All sites
                # return to one resident; in these cuts direct exterior grants are zero.
                recovered=Counter()
                for (h,j),n in tx.items():
                    recovered[h]+=n
                    v=sites[h]["near"][j]
                    if v in outside:
                        recovered[v]-=n
                assert min(recovered.values(),default=0)>=0 and +recovered==receipts
                # Independent comparison of each exterior endpoint's actual credit increment.
                actual_rx={}
                for key,encoded in book["words"].items():
                    h=int(key)
                    if h in outside:
                        n=sum(w%8>=3 for w in bytes.fromhex(encoded))
                        if n: actual_rx[h]=n
                assert rx==actual_rx
                probe=forecast_probe(book,sites,outside,tx,rx)
                retained[name].append((mask,receipts,tx,probe))
        for name,rows in retained.items():
            info={"settings":16,"exteriorIssues":sum(sum(tx.values()) for _,_,tx,_ in rows),
                  "checkedFundedProbes":sum(p is not None for *_,p in rows),
                  "checkedExteriorArrivals":sum(p is not None and p[-1] is not None for *_,p in rows)}
            if mode=="location":
                info["distinctRecipientVectors"]=len({tuple(sorted(p.items())) for _,p,_,_ in rows})
                info["distinctExteriorTables"]=len({tuple(sorted(tx.items())) for _,_,tx,_ in rows})
                if level==202:
                    info["sameFourGrants"]=example(rows,sites,data["sink"])
                    info["sameFourGrantsDifferentProbePayee"]=example(rows,sites,data["sink"],require_probe=True)
            output["cuts"][name][mode]=info
    return output


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record",action="store_true")
    options=parser.parse_args()
    if not __debug__: parser.error("Checks use Python assertions")
    results={f"{l}/{s}":scan(l,s) for l,s in product((0,3,202),(1499,1500))}
    out=HERE/"readings.json"
    if options.record: out.write_text(json.dumps(results,indent=2,sort_keys=True)+"\n")
    else: assert results==json.loads(out.read_bytes())
    for k,v in results.items():
        print(k,{n:[i["interior"],i["exterior"],i["location"]["distinctExteriorTables"]] for n,i in v["cuts"].items()})
