"""Can a local outlet book distinguish the funding identity of a collected unit?"""
from collections import deque
from hashlib import sha256
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
CURRENT = LAW/"experiments/collective_current"
sys.path[:0] = [str(CURRENT),str(LAW)]
from read import book_order
from engine import prepare


def attribution(arm,sink):
    order,stamps = book_order(arm["local"],sink)
    pulse = arm["pulse"]
    grants = [49] + ([] if arm["reference"] is None else [arm["reference"]])
    positions = tuple(grants)
    if pulse:
        grants.append(pulse["home"])
        positions += ("unreleased",)
    states = {positions}
    for u,k,n,is_receipt in order:
        ticket=(u,k,n)
        dest=arm["local"][str(u)]["near"][k]
        # Working labels leave the payer on issue, travel with this ticket,
        # and become available at the receiving site's actual entry.
        start,finish = (ticket,dest) if is_receipt else (u,ticket)
        states = {s[:i]+(finish,)+s[i+1:]
                  for s in states for i,where in enumerate(s) if where==start}
        assert states
        if pulse and stamps[u,k,n,is_receipt]==(pulse["home"],pulse["afterEntry"],pulse["credit"]):
            assert not is_receipt and all(s[-1]=="unreleased" for s in states)
            states={s[:-1]+(pulse["home"],) for s in states}
    assert all(arm["local"][str(u)]["near"][k]==sink for s in states for u,k,_ in s)
    return grants,states


def paid_words(arm,u):
    return bytes.fromhex(arm["local"].get(str(u),{}).get("words",""))


def comparison(first,second,end,arms,mesh):
    x,y=(arms[k] for k in (first,second))
    assert x["local"][str(end)]==y["local"][str(end)]
    a,w,end_row=x["local"][str(end)],paid_words(x,end),[]
    credit,entry=a["credit"],a["credit"]+a["debit"]
    ordinals=list(a["sent"])
    for word in w:
        entry+=1
        op=word%8
        if op<3:
            peer=a["near"][op]
            ordinals[op]+=1
            ticket=ordinals[op]
        else:
            peer=a["priority"][op-3]
            credit+=1
            ticket=None
        end_row.append([entry,credit,"receipt" if op>=3 else "issue",peer,word//8,ticket])
    t=(end,w[-1]%8,end_row[-1][-1])
    owners=[]
    for arm in (x,y):
        grants,states=attribution(arm,mesh.sink)
        owners.append(dict(grants=grants,assignments=sorted(states),
                           endGrantSites=sorted({grants[s.index(t)] for s in states})))
    dist={end:0}
    queue=deque([end])
    while queue:
        u=queue.popleft()
        for v in map(int,mesh.near[u]):
            if v!=mesh.sink and v not in dist:
                dist[v]=dist[u]+1
                queue.append(v)
    different={u for u in dist if paid_words(x,u)!=paid_words(y,u)}
    nearest=min(dist[u] for u in different)
    witnesses=sorted(u for u in different if dist[u]==nearest)
    inside={u for u in dist if dist[u]<nearest}
    assert all(paid_words(x,u)==paid_words(y,u) for u in inside)
    # A laboratory admitting a grant can also know its local preparation.
    admissions={u for u in (x["reference"],y["reference"],
                (x["pulse"] or {}).get("home"),(y["pulse"] or {}).get("home")) if u is not None}
    common={u for u in admissions
            if (x["reference"]==u)==(y["reference"]==u)
            and ((x["pulse"] or {}).get("home")==u)==((y["pulse"] or {}).get("home")==u)}
    prepared_distance=min((dist[u] for u in admissions-common), default=None)
    sample={}
    for u in witnesses:
        left,right=paid_words(x,u),paid_words(y,u)
        idx=next((i for i,(a,b) in enumerate(zip(left,right)) if a!=b),min(len(left),len(right)))
        opening=x["local"].get(str(u),y["local"].get(str(u)))
        version=opening["credit"]+opening["debit"]+idx+1
        sample[u]=dict(entry=version,a=left[idx:idx+1].hex(),b=right[idx:idx+1].hex())
    return dict(arms=[first,second],endpoint=end,endpointWords=w.hex(),endRows=end_row,
                possibleFunding=owners,changes=len(different),identicalRadius=nearest-1,
                identicalStations=len(inside),nearestChanges=sample,
                nearestDifferentAdmission=prepared_distance)


def run():
    path=LAW/"experiments/flight_detection/books.json.gz"
    published=json.loads((CURRENT/"flight.json").read_bytes())
    assert sha256(path.read_bytes()).hexdigest()==published["sourceSHA256"]
    raw=json.loads(gzip.decompress(path.read_bytes()))
    mesh=prepare(202,placement=1,seed=1499,stock=4,reverse_priority=True)
    assert mesh.sink==raw["sink"]
    cases=[("original-51","original-103",2683),("reference-shut","original-51",2683),
           ("reference-51","reference-103",330)]
    reports=[comparison(a,b,u,raw["arms"],mesh) for a,b,u in cases]
    roster={r["joint"]:r["actualNewExitOwnerSites"] for r in published["comparisons"]}
    for report in reports:
        for arm,owners in zip(report["arms"],report["possibleFunding"]):
            assert owners["endGrantSites"]==roster[arm]
    return dict(archiveSHA256=published["sourceSHA256"],comparisons=reports)


if __name__=="__main__":
    result=run()
    out=HERE/"readings.json"
    raw=json.dumps(result,indent=2)+"\n"
    if sys.argv[1:]==["--write"]:
        out.write_text(raw)
    else:
        assert out.read_text()==raw
    for r in result["comparisons"]:
        print(r["arms"],r["endpointWords"],r["identicalRadius"],r["identicalStations"],r["nearestChanges"])
