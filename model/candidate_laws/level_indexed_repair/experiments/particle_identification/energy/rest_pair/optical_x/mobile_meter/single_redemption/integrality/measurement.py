"""Rebuild the nine counters, vacancy stops and stationary door averages from tickets."""
from collections import Counter
from fractions import Fraction
from itertools import accumulate
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "read.py"))
SOLVE = run_path(str(HERE.parents[1] / "receipt_phase/panel/read.py"))["solve"]
S, G = PARENT["S"], PARENT["G"]
CREW, OUT = PARENT["CREW"], PARENT["OUT"]
P,Y = G["P"],G["Y"]
T,Z = S["T"],S["Z"]
WARM = 364+S["WARM"]
DONORS=S["schedule"](WARM)
SCORED=set(S["scored"](WARM))
RECURRENT=set(G["phases"]())
CASES={
    "full":((),None,False), "vacant-Y":((Y,),None,False),
    "vacant-Y-redeem-P":((Y,),P,False), "all-vacant":(CREW,None,False),
    "all-vacant-redeem-P":(CREW,P,False), "paid-turn":((),None,True),
    "Y-cut-vacant-PY":((P,Y),None,True), "Y-cut-vacant-PY-redeem-Y":((P,Y),Y,True),
}


def load(path):
    with gzip.open(path,"rt") as f:
        return json.load(f)


def read(key, case, base, graph, pilots):
    holes,admission,turned=CASES[key]
    n=len(DONORS)+1
    received,issued=Counter(),Counter()
    words={int(u):bytes.fromhex(s) for u,s in case["books"].items()}
    for u,word in words.items():
        for op in word:
            assert 0<=op<6
            if op<3:
                issued[u,graph[str(u)][0][op]]+=1
            else:
                received[graph[str(u)][1][op-3],u]+=1
    assert issued==received
    assert set(pilots)==set(OUT) and len(set(pilots.values()))==7
    for pilot in pilots.values():
        payees=graph[str(pilot)][0]
        assert set(payees).isdisjoint(CREW) and all(issued[pilot,v]==n for v in payees)
    bins={}
    for v,pilot in pilots.items():
        count=0
        closing=[]
        for op in words[v]:
            assert op>=3
            u=graph[str(v)][1][op-3]
            if u in CREW:
                count+=1
            elif u==pilot:
                closing.append(count)
                count=0
            else:
                assert u in pilots.values()
        assert count==0 and len(closing)==n and max(closing)<=1
        bins[v]=closing
    initial=case["initial"]
    assert all(base[str(u)][0]==1 and initial[str(u)]==[
        int(u not in holes),(base[str(u)][1]+int(turned and u==P))%3] for u in CREW)
    if turned:
        u,v,o,i,d,c=case["receipt"]
        assert (u,v)==(P,Y)
        assert graph[str(P)][0][o]==Y and graph[str(Y)][1][i-3]==P
        assert case["start"][str(P)][0]==d and case["start"][str(Y)][1]==c
        assert case["preparation"]=={str(P):bytes([o]).hex(),str(Y):bytes([i]).hex()}
    else:
        assert case["receipt"] is None and case["preparation"]=={}
    stock={u:initial[str(u)][0] for u in CREW}
    hands={u:initial[str(u)][1] for u in CREW}
    actual={u:bytearray() for u in CREW}
    phase=set()
    fill=None
    for idx,donor in enumerate((admission,*DONORS)):
        u=donor
        while u in stock:
            if stock[u]==0:
                stock[u]=1
                u=None
                break
            op=hands[u]
            v=graph[str(u)][0][op]
            hands[u]=(op+1)%3
            actual[u].append(op)
            if v in stock:
                actual[v].append(3+graph[str(v)][1].index(u))
            u=v
        assert all(bins[v][idx]==int(v==u) for v in OUT)
        if idx==0:
            actual_loading={str(v):t.hex() for v,t in actual.items() if t}
            assert actual_loading==case["loading"]
            assert len(actual_loading)==(2 if key=="vacant-Y-redeem-P" else 0)
        if fill is None and all(stock.values()):
            fill=idx
        if idx in SCORED:
            phase.add(tuple(hands[h] for h in CREW))
    assert all(actual[u]==words[u] for u in CREW)
    assert phase==RECURRENT and len(phase)==len(SCORED)
    assert fill==case["filled_at"]<=364
    totals={v:sum(x for i,x in enumerate(accumulate(bins[v])) if i in SCORED) for v in OUT}
    return totals,tuple(bins[v][0] for v in OUT)


def harmonic(outlets):
    # Independent Dirichlet solve for this physical working graph and these
    # measured gains. One row per worker, with external values on its RHS.
    lhs=[[3*int(u==v)-int(v in G["PEERS"](u)) for v in CREW] for u in CREW]
    rhs=[sum(outlets.get(v,0) for v in G["PEERS"](u) if v in OUT) for u in CREW]
    h,det=SOLVE(lhs,rhs)
    assert det
    return {**outlets,**dict(zip(CREW,h,strict=True))}


def opening(case,h):
    return sum(n*h[int(u)]+sum(h[int(u)]-h[v] for v in G["PEERS"](int(u))[:k])
               for u,(n,k) in case["initial"].items())


def main():
    evidence=load(HERE/"books.json.gz")
    previous=load(HERE.parent/"receipts.json.gz")["5/1/P"]
    assert evidence["tickets"]==previous["tickets"] and evidence["initial"]==previous["initial"]
    assert evidence["graph"]==previous["graph"] and evidence["pilots"]==previous["pilots"]
    assert set(evidence["cases"])==set(CASES)
    pilots={int(v):u for v,u in evidence["pilots"].items()}
    totals={}
    for key,case in evidence["cases"].items():
        totals[key],first=read(key,case,evidence["initial"],evidence["graph"],pilots)
        # Every extra unit either fills a vacancy or stops at the prepared Y.
        # No exterior receiver was paid at the loading closure on these arms.
        assert not any(first)
    columns,measured=PARENT["standards"]()
    groups=PARENT["CAL"]["GROUPS"]
    restricted={v:w for group,w in zip(groups,(3,Fraction(45,16),-3,Fraction(-73,32)),strict=True) for v in group}
    unrestricted=dict(zip(OUT,(-2,1,Fraction(-5,2),3,-3,-3,0,1,2),strict=True))
    standards=[G["MAP"][G["METER"][k]] for k in ("T","Z","C","N")]
    prices=[]
    for name,weight in (("four groups",measured),("changed four groups",restricted),
                        ("nine separate gains",unrestricted)):
        h=harmonic({v:weight.get(v,0) for v in OUT})
        quat=[sum(n*weight.get(v,0) for v,n in columns[u].items())/Fraction(822) for u in standards]
        assert quat==[h[u] for u in standards]
        delta={}
        for key,case in evidence["cases"].items():
            seen=sum((totals[key][v]-totals["full"][v])*h[v] for v in OUT)/Fraction(len(SCORED))
            predicted=opening(case,h)-opening(evidence["cases"]["full"],h)+h.get(CASES[key][1],0)
            assert seen==predicted
            delta[key]=seen
        differences=[delta["vacant-Y-redeem-P"]-delta["vacant-Y"],
                     delta["all-vacant-redeem-P"]-delta["all-vacant"],
                     delta["Y-cut-vacant-PY-redeem-Y"]-delta["Y-cut-vacant-PY"],delta["paid-turn"]]
        prices.append((quat,differences))
        print(name,"T/Z/C/N",*[str(v) for v in quat],"P on one/eight vacancies; Y; paid turn",
              *[str(x) for x in differences])
        if name=="four groups":
            assert all(v.denominator==1 for v in delta.values())
            print("Readings relative to full", {k:int(q) for k,q in delta.items()})
    assert prices[0]==([1,1,0,0],[-1,-1,-3,2])
    assert prices[1][0]==[1,1,0,Fraction(3,16)] and prices[1][1][:2]==[Fraction(-1,2)]*2
    assert prices[2]==([1,1,0,0],[Fraction(1,2),Fraction(1,2),Fraction(1,2),0])
    deck=json.loads((HERE/"replay.json").read_text())
    assert (deck["id"],deck["rows"])==("signed-work-with-vacancies",["OW-01","OW-12"])
    assert [[v["value"] for v in f["values"]] for f in deck["frames"]]==[
        ["0","−1 / −3"],["0","+2"],[str(prices[1][0][3]),"+1/2 / +1/2"]]
    assert all((HERE/f["evidence"]).is_file() for f in deck["frames"])
    return prices


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
