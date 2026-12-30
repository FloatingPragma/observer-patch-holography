"""Read historical contact directions, paired purchases, and independent subsequent free flights."""
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PRICE = run_path(str(HERE.parents[1] / "forecast.py"))
BASE = PRICE["F"]["BASE"]
METERS = (5,12,25,18,35)
TURNS = {18:(7,35),35:(18,52)}
BIDS = (6,12,24)


def book(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def enroll(roster, additions):
    for name,row in additions.items():
        u = int(name)
        assert u not in roster or roster[u] == row
        roster[u] = row


def entrance(tape,home):
    local = bytes.fromhex(tape.get(str(home),""))
    assert all(0<=op<6 for op in local)
    return [local.count(k) for k in (3,4,5)]


def bearing(source,reference,ports):
    deltas = [sum(entrance(source,u))-sum(entrance(reference,u)) for u in ports]
    return [2*d - sum(deltas[j] for j in range(3) if j!=i) for i,d in enumerate(deltas)]


def historical(plan):
    data,roster,*_ = PRICE["P"]["inputs"]()
    old = book(HERE.parents[1]/"books.json.gz")
    enroll(roster,old["roster"])
    flight = book(HERE.parents[2]/"books.json.gz")["97"]["12-14"]["12"]
    route,_ = PRICE["F"]["P"]["FREE_READ"]["recorded_route"](12,flight,roster,data["sink"])
    assert sum(route[i:i+4]==[7,18,35,52] for i in range(len(route)-3))==1
    opening = data["panels"]["97"]["source"]
    bids = old["books"]["97"]["bids"]
    for b,(predecessor,successor) in TURNS.items():
        local = bytes.fromhex(opening[str(b)])
        assert 3<=local[0]<6 and roster[b][1][local[0]-3]==predecessor
        assert successor in roster[b][0]
        for n in BIDS:
            row = plan["historical"][f"{b}/{n}"]
            ports = row["ports"]
            assert ports==roster[b][0] and len(set(ports))==3
            for source in (5,12,25):
                scores = bearing(bids[str(n)][str(source)],bids[str(n)][str(b)],ports)
                assert scores == row["readings"][str(source)]
                assert [u for u,s in zip(ports,scores,strict=True) if s==max(scores)]==[predecessor]
                if source==5:
                    assert max(scores)=={18:(10,16,22),35:(3,5,12)}[b][BIDS.index(n)]
    return roster,data["sink"],bids


def funding(name,b,n,ports):
    if name=="centre":
        return {str(b):n}
    result = {str(u):n//3 for u in ports}
    if name!="uniform":
        index,mode = name.split("/")
        sign = {"plus":1,"minus":-1}[mode]
        for u in result:
            result[u] += sign*(2 if u==index else -1)
    assert min(result.values())>=0 and sum(result.values())==n
    return {u:k for u,k in result.items() if k}


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    plan = json.loads((HERE/"forecast.json").read_text())
    roster,sink,bids = historical(plan)
    archive = book(HERE/"books.json.gz")
    enroll(roster,archive["enrolled"])
    keys = {f"{b}/{n}" for b in TURNS for n in BIDS}
    assert set(archive["cases"])==set(plan["cases"])==set(plan["historical"])==keys
    for b,(predecessor,_) in TURNS.items():
        ports = roster[b][0]
        for n in BIDS:
            key = f"{b}/{n}"
            arms,forecasts = archive["cases"][key],plan["cases"][key]
            names = {"centre","uniform",*(f"{u}/{s}" for u in ports for s in ("minus","plus"))}
            assert set(arms)==set(forecasts)==names
            paid,routes = {},{}
            for name,actual in arms.items():
                expected = forecasts[name]
                assert actual["funding"]==funding(name,b,n,ports)==expected["funding"]
                edges,_ = BASE["tickets"](actual["purchase"],roster,sink)
                paid[name] = edges
                assert [[u,v,k] for (u,v),k in sorted(edges.items())]==expected["edges"]
                for u in METERS:
                    read = entrance(actual["purchase"],u)
                    assert read==[edges[v,u] for v in roster[u][1]]==expected["receipts"][str(u)]
                routes[name] = {}
                assert set(actual["flights"])==set(expected["flights"])=={str(b),"12"}
                for u in (b,12):
                    trace = actual["flights"][str(u)]
                    route,_ = PRICE["F"]["P"]["FREE_READ"]["recorded_route"](u,trace,roster,sink)
                    assert route==expected["flights"][str(u)]
                    routes[name][u] = route
            assert paid["centre"] == paid["uniform"] + Counter({(b,u):n//3 for u in ports})
            assert arms["centre"]["flights"] == arms["uniform"]["flights"]
            centre,uniform = (arms[k]["purchase"] for k in ("centre","uniform"))
            assert centre == bids[str(n)][str(b)]
            assert all(sum(entrance(centre,u))-sum(entrance(uniform,u))==n//3 for u in ports)
            for source in (5,12,25):
                value = bearing(bids[str(n)][str(source)],uniform,ports)
                assert value==plan["historical"][key]["readings"][str(source)]
            diff5 = []
            for u in ports:
                plus,minus = f"{u}/plus",f"{u}/minus"
                delta = [sum(entrance(arms[plus]["purchase"],v))-sum(entrance(arms[minus]["purchase"],v))
                         for v in METERS]
                diff5.append(delta[0])
                lengths = [len(routes[plus][v])-len(routes[minus][v]) for v in (b,12)]
                print("turn",b,"budget",n,"bias toward",u,"credit changes at",METERS,delta,
                      "transfer-count changes for releases at",(b,12),lengths)
            assert diff5[ports.index(predecessor)]=={18:(2,3,2),35:(3,1,3)}[b][BIDS.index(n)]
            if b==35 and n==24:
                assert dict(zip(ports,diff5,strict=True))=={18:3,52:3,56:0}
    print("All 48 directed purchases, two free-flight records per arm, and equal-cost controls passed.")


if __name__ == "__main__":
    main()
