"""Equal-cost local input contrasts on the 97-source opening, with independently released probes."""
from collections import Counter
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE.parent / "source_meter/forecast.py"))
BASE = S["P"]["F"]["BASE"]
CENTRES = {18:7,35:18}
BIDS = (6,12,24)
METERS = (5,12,25,18,35)


def purchases(b,n,ports):
    mean = n//3
    yield "centre", {b:n}
    yield "uniform", {u:mean for u in ports}
    for u in ports:
        for sign,name in ((-1,"minus"),(1,"plus")):
            grants = {v:mean+sign*(2 if u==v else -1) for v in ports}
            assert min(grants.values())>=0 and sum(grants.values())==n
            yield f"{u}/{name}",{v:k for v,k in grants.items() if k}


def settle(grants,s,h,roster,sink):
    """Count directed tickets from legal single-payer stabilizations; check both funding orders."""
    state = None
    for seq in (list(grants.items()),list(reversed(grants.items()))):
        stock,phase=s,h
        all_edges = Counter()
        for u,k in seq:
            _,issues,next_stock,next_phase = S["after_purchase"](u,k,stock,phase,roster,sink)
            for v,number in issues.items():
                laps,tail=divmod(number,3)
                for i in range(3):
                    count = laps+(i<tail)
                    if count:
                        w = roster[v][0][(phase[v]+i)%3]
                        all_edges[v,w] += count
            stock,phase=next_stock,next_phase
        if state is not None:
            assert state == (all_edges,stock,phase)
        state=(all_edges,stock,phase)
    return state


def historical(b,n,ports,bids):
    answer={}
    base=S["credits"](bids[str(n)][str(b)])
    for source in (5,12,25):
        other = S["credits"](bids[str(n)][str(source)])
        diff = [other[u]-base[u] for u in ports]
        answer[str(source)] = [3*x-sum(diff) for x in diff]
    return answer


def make():
    s,h,roster,sink,bids = S["opening"]()
    historical_data,book = {},{}
    for b,prev in CENTRES.items():
        ports = roster[b][0]
        assert prev in ports
        for n in BIDS:
            key=f"{b}/{n}"
            hist=historical(b,n,ports,bids)
            historical_data[key]={"ports":ports,"readings":hist}
            assert all(max(row)==row[ports.index(prev)] and row.count(max(row))==1 for row in hist.values())
            record,states = {},{}
            for arm,grants in purchases(b,n,ports):
                edges,stock,phase=settle(grants,s,h,roster,sink)
                states[arm]=(edges,stock,phase)
                receipts = {str(u):[edges[v,u] for v in roster[u][1]] for u in METERS}
                flights = {str(u):BASE["local_route"](u,roster,sink,stock,phase) for u in (b,12)}
                record[arm] = {"funding":{str(u):k for u,k in grants.items()},
                               "receipts":receipts,"flights":flights,
                               "edges":[[u,v,k] for (u,v),k in sorted(edges.items())]}
            centre,equal = states["centre"],states["uniform"]
            assert centre[1:]==equal[1:]
            assert centre[0]==equal[0]+Counter({(b,u):n//3 for u in ports})
            assert record["centre"]["flights"]==record["uniform"]["flights"]
            book[key]=record
    return {"historical":historical_data,"cases":book}


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--freeze"]):
        raise SystemExit("Enable assertions. --freeze writes a new prospective catalogue.")
    result=make()
    raw=json.dumps(result,sort_keys=True,separators=(",",":"))+"\n"
    out=HERE/"forecast.json"
    if sys.argv[1:]:
        with out.open("x") as file:
            file.write(raw)
    assert out.read_text()==raw
    for label,case in result["cases"].items():
        b,n=map(int,label.split("/"))
        p=CENTRES[b]
        def at(arm,u):
            return sum(case[arm]["receipts"][str(u)])
        print(label,"predecessor",p,"receipts at 5 (minus, plus)",
              at(f"{p}/minus",5),at(f"{p}/plus",5))
