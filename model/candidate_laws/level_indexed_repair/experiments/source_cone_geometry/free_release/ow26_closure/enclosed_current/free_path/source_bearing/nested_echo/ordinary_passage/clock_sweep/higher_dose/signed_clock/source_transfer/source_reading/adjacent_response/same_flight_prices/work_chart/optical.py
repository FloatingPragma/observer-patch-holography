"""Check finite fitted optical travel times and two directed impossibility certificates."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE/"causal.py"))
HOMES = C["G"]["HOMES"]
PAIRS = tuple(combinations(HOMES,2))
S = 10**9


def price_error(prices,rho):
    """Upper bound on all absolute distance deviations; square roots rounded outwards."""
    worst = Q()
    for pair,sq in prices.items():
        base = isqrt((sq*S*S).__floor__())
        lo,hi = Q(base,S),Q(base+1,S)
        assert lo*lo<=sq<hi*hi
        worst = max(worst, abs(rho[pair]-lo), abs(rho[pair]-hi))
    return worst


def check_fit(prefix,fit,parents,order,unit):
    events = [(u,i) for u in HOMES for i in range(1,prefix+1)]
    rel = C["relations"](parents,order,events)
    assert len(fit["rho"])==len(PAIRS)
    rho = {p:Q(v,unit) for p,v in zip(PAIRS,fit["rho"])}
    table = {int(u):dates for u,dates in fit["t"].items()}
    assert tuple(sorted(table))==HOMES and all(len(x)==prefix for x in table.values())
    t = {(u,i):Q(v,unit) for u,dates in table.items() for i,v in enumerate(dates,1)}
    def d(u,v):
        return rho[tuple(sorted((u,v)))] if u!=v else Q()
    triangles = [d(u,v)+d(v,w)-d(u,w) for u,v,w in permutations(HOMES,3)]
    ordered,apart = [],[]
    for a,b,chain in rel:
        threshold = d(a[0],b[0])
        if chain:
            ordered.append(t[b]-t[a]-threshold)
        else:
            apart.append(threshold-abs(t[b]-t[a]))
    assert min(rho.values())>0 and min(triangles)>0 and min(ordered)>0 and min(apart)>0
    assert (len(ordered),len(apart))=={3:(284,67),4:(510,120),5:(808,182)}[prefix]
    assert min(ordered)==min(apart)==Q(12,10000)
    assert min(triangles)==Q({3:3149,4:3137,5:1655}[prefix],10000)
    caps = {3:1867,4:1871,5:2171}
    for k,squared in C["G"]["measurements"]():
        bound=price_error(squared,rho)
        assert bound<Q(caps[prefix],10000)
        print(prefix,"pages; work bid",k,"maximum absolute distortion <",float(bound)+1e-9)
    print(prefix,"pages: order / unrelated",len(ordered),len(apart),"strict triangle margin",min(triangles))


def route_contradiction(parents,order,comparisons):
    """Each comparison bounds a directed delay by actual ordered or unrelated times."""
    events=sorted({e for _,a,b in comparisons for e in (a,b)})
    rel=C["relations"](parents,order,events)
    chain={(a,b) for a,b,c in rel if c}
    apart={frozenset((a,b)) for a,b,c in rel if not c}
    coefficients=Counter()
    strict=0
    for kind,a,b in comparisons:
        # Add left sides of inequalities with right side zero.
        if kind=="apart":
            assert frozenset((a,b)) in apart and a[0]!=b[0]
            coefficients["time",b]+=1
            coefficients["time",a]-=1
            coefficients["threshold",a[0],b[0]]-=1
            strict+=1
        else:
            assert (a,b) in chain
            coefficients["time",a]+=1
            coefficients["time",b]-=1
            if kind=="leg":
                assert a[0]!=b[0]
                coefficients["threshold",a[0],b[0]]+=1
            else:
                assert kind=="local" and a[0]==b[0] and a[1]<b[1]
                strict+=1
    assert strict and not any(coefficients.values())
    print(len(comparisons),"relations cancel in the same directed thresholds, strict clauses",strict)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parents,order,_=C["graph"]()
    data=json.loads((HERE/"optical_fit.json").read_text())
    assert tuple(data["homes"])==HOMES and data["denominator"]==10000
    for p in (3,4,5):
        check_fit(p,data["prefixes"][str(p)],parents,order,data["denominator"])
    # Six signed pages. Two windows bound the same directed route sums oppositely.
    route_contradiction(parents,order,[
        ("leg",(5,3),(16,1)), ("local",(16,1),(16,2)), ("leg",(16,2),(7,2)),
        ("local",(7,2),(7,4)), ("apart",(12,1),(7,4)), ("local",(12,1),(12,2)),
        ("apart",(5,3),(12,2)), ("leg",(5,6),(12,4)), ("leg",(12,4),(7,5)),
        ("apart",(16,3),(7,5)), ("apart",(5,6),(16,3)),
    ])
    # Six actual earnings per home. Translate each receipt number into its signed local page.
    _,books,_,_=next(row for row in C["W"]["preparations"]() if row[0]==(97,))
    receipts={u:[(u,i) for i,op in enumerate(bytes.fromhex(books[str(u)]),1) if op>=3]
              for u in (5,7,12,16)}
    def r(u,n):
        return receipts[u][n-1]
    assert (r(12,5),r(12,6))==((12,9),(12,10))
    route_contradiction(parents,order,[
        ("leg",r(16,1),r(7,2)), ("leg",r(7,2),r(5,4)),
        ("apart",r(16,1),r(12,3)), ("apart",r(12,3),r(5,4)),
        ("leg",r(16,2),r(12,5)), ("local",r(12,5),r(12,6)), ("leg",r(12,6),r(5,6)),
        ("apart",r(16,2),r(7,3)), ("apart",r(7,3),r(5,6)),
    ])


if __name__=="__main__":
    main()
