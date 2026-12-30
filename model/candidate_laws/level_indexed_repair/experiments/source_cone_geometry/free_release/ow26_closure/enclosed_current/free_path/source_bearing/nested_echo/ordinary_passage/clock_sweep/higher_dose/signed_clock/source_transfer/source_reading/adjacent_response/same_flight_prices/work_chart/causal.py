"""Test fixed-site causal cones on the signed preparation and the purchased work ranges."""

from collections import defaultdict, deque
from fractions import Fraction
from itertools import combinations
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "glued.py"))
PASSAGE = next(p for p in HERE.parents if p.name=="ordinary_passage")
W = run_path(str(PASSAGE / "independent_clock/window_ratio/window.py"))
SCALE = 10**8


def graph(preparation=None):
    if preparation is None:
        preparation = next(x for x in W["preparations"]() if x[0] == (97,))
    _,books,paid,received = preparation
    nodes={(int(u),i) for u,t in books.items() for i in range(1,len(t)//2+1)}
    parents={e:set() for e in nodes}
    for e in nodes:
        u,i=e
        if i>1:
            parents[e].add((u,i-1))
    assert paid.keys()==received.keys()
    used_pages=set()
    for ticket,(i,_) in paid.items():
        u,v,_=ticket
        j=received[ticket][0]
        assert bytes.fromhex(books[str(u)])[i-1]<3<=bytes.fromhex(books[str(v)])[j-1]
        assert (u,i) not in used_pages and (v,j) not in used_pages
        used_pages.update(((u,i),(v,j)))
        parents[v,j].add((u,i))
    assert used_pages==nodes and len(nodes)==2*len(paid)
    after=defaultdict(list)
    pending={}
    for e,precursors in parents.items():
        pending[e]=len(precursors)
        for a in precursors:
            after[a].append(e)
    ready=deque(sorted(e for e in nodes if not pending[e]))
    order=[]
    while ready:
        e=ready.popleft();order.append(e)
        for child in after[e]:
            pending[child]-=1
            if not pending[child]:
                ready.append(child)
    assert len(order)==len(nodes)
    return parents,order,len(paid)


def relations(parents,order,events):
    keys={e:1<<i for i,e in enumerate(events)}
    past={}
    for e in order:
        mask=0
        for p in parents[e]:
            mask|=past[p]|keys.get(p,0)
        past[e]=mask
    out=[]
    for a,b in combinations(events,2):
        if past[b]&keys[a]:
            out.append((a,b,True))
        elif past[a]&keys[b]:
            out.append((b,a,True))
        else:
            out.append((a,b,False))
    return out


def bounds(q):
    low=isqrt((q*SCALE**2).__floor__())
    return low,low+int(low**2!=q*SCALE**2)


def constraints(rel,squared,inner):
    # Return edges (u,v,k): date(v)-date(u)<=k in multiples of 1/SCALE.
    out=[]
    for a,b,chain in rel:
        if a[0]==b[0]:
            assert chain
            out.append((b,a,-1 if inner else 0))
            continue
        lo,hi=bounds(squared[tuple(sorted((a[0],b[0])))])
        if chain:
            out.append((b,a,-hi-1 if inner else -lo))
        else:
            upper=lo-1 if inner else hi
            out.extend(((a,b,upper),(b,a,upper)))
    return out


def solve(events,edges):
    times=dict.fromkeys(events,0);pre={}
    for _ in events:
        changed=None
        for a,b,k in edges:
            if times[b]>times[a]+k:
                times[b]=times[a]+k
                pre[b]=(a,b,k);changed=b
        if changed is None:
            assert all(times[b]-times[a]<=k for a,b,k in edges)
            m=min(times.values())
            return {e:t-m for e,t in times.items()},None
    v=changed
    for _ in events:
        v=pre[v][0]
    cycle=[pre[v]]
    while cycle[-1][0]!=v:
        cycle.append(pre[cycle[-1][0]])
    cycle.reverse()
    assert sum(k for _,_,k in cycle)<0
    return None,cycle


def suffix_bound(squared, chain, middle):
    lower = sum(bounds(squared[tuple(sorted((a[0],b[0])))])[0]
                for a,b in zip(chain,chain[1:]))
    upper = sum(bounds(squared[tuple(sorted((e[0],middle[0])))])[1]
                for e in (chain[0],chain[-1]))
    assert lower > upper
    return lower-upper, Fraction(lower-upper,lower+upper)


def obstruction(relations, squared, chain, middle):
    ordered = {(a,b) for a,b,comparable in relations if comparable}
    unordered = {frozenset((a,b)) for a,b,comparable in relations if not comparable}
    assert all((a,b) in ordered for a,b in zip(chain,chain[1:]))
    assert all(frozenset((middle,x)) in unordered for x in (chain[0],chain[-1]))
    return suffix_bound(squared,chain,middle)


def fit_table(relations, squared, dates):
    # Coordinates are signed pages paired with dates in hundredths of a work unit.
    # The inner rounded inequalities include at least 1/SCALE of slack already.
    ticks={event: t*(SCALE//100) for event,t in dates.items()}
    for x,y,k in constraints(relations,squared,True):
        assert ticks[y]-ticks[x]+SCALE//20-1 <= k


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parents,order,paid=graph()
    homes=G["HOMES"]
    assert (len(order),paid,len({u for u,k in order}))==(6526,3263,152)
    _,books,_,_=next(x for x in W["preparations"]() if x[0]==(97,))
    page=lambda homes,n: tuple((u,i) for u in homes for i in range(1,n+1))
    credits={u:[(u,i) for i,op in enumerate(bytes.fromhex(books[str(u)]),1) if op>=3] for u in homes}
    receipt=lambda n: tuple(e for u in homes for e in credits[u][:n])
    windows = {
        "two pages": page(homes,2), "three pages": page(homes,3),
        "one receipt": receipt(1),"two receipts": receipt(2),
        "four stations": page((7,18,35,52),6),
    }
    charts = {
        "two pages": (0,5,195,216,131,136,121,126,334,339,226,231,321,326,436,441,531,536),
        "one receipt": (0,105,73,99,233,185,210,320,410),
        "four stations": (0,5,10,15,20,25,115,120,125,130,135,140,227,232,237,242,
                          260,265,332,337,355,360,365,370),
    }
    benchmarks = {"two pages":123,"three pages":284,"one receipt":26,"two receipts":118,
                  "four stations":272}
    chains={
        "three pages": ([(5,3),(16,1),(7,2),(16,3)],(12,1)),
        "two receipts": ([(5,4),(12,3),(5,8),(25,3)],(16,1)),
    }
    # Verify three actual communication paths, including homes outside the charts.
    for path in (((5,3),(14,1),(14,2),(29,1),(29,2),(16,1)),
                 ((16,1),(16,2),(7,2)), ((7,2),(7,3),(7,4),(16,3))):
        assert all(a in parents[b] for a,b in zip(path,path[1:]))
    meters=list(G["measurements"]())
    for name,events in windows.items():
        assert set(events)<=parents.keys()
        rel=relations(parents,order,events)
        assert sum(pos for _,_,pos in rel)==benchmarks[name]
        print(name,len(events),"events,",benchmarks[name],"comparable pairs of",len(rel))
        for bid,squared in meters:
            if name in charts:
                fit_table(rel,squared,dict(zip(events,charts[name],strict=True)))
                continue
            missed, relative=obstruction(rel,squared,*chains[name])
            dates,cycle=solve(events,constraints(rel,squared,False))
            assert dates is None and cycle
            print("bid",bid,"minimum certified violation",round(missed/SCALE,6),
                  "relative uniform tolerance must exceed",round(float(relative),6))
    print("Each of the three positive windows fits the very same rational dates"
          " on all three work rulers with at least 0.05 slack.")


if __name__=='__main__':
    main()
