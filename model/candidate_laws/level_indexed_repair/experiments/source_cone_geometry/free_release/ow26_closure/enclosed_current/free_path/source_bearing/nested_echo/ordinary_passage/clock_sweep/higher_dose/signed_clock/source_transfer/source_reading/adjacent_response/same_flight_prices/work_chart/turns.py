"""Read two changes of direction from bilateral work prices on the same free flight."""
from fractions import Fraction as Q
from math import asin, degrees, sqrt
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent/"forecast.py"))
F = P["F"]


def load_prices():
    data, roster, _, _, _, _ = P["P"]["inputs"]()
    prices = json.loads(gzip.decompress((HERE.parent/"books.json.gz").read_bytes()))
    for name,doors in prices["roster"].items():
        key = int(name)
        assert key not in roster or roster[key]==doors
        roster[key] = doors
    flights = json.loads(gzip.decompress((HERE.parents[1]/"books.json.gz").read_bytes()))
    for q in ("95","97"):
        path = F["P"]["FREE_READ"]["recorded_route"](12,flights[q]["12-14"]["12"],roster,data["sink"])[0]
        for bid,book in sorted(prices["books"][q]["bids"].items(),key=lambda item:int(item[0])):
            n = {int(h):F["BASE"]["tickets"](v,roster,data["sink"])[1] for h,v in book.items()}
            d = {(u,v): n[u][u]+n[v][v]-n[u][v]-n[v][u] for u in n for v in n}
            assert all(d[u,u]==0 for u in n) and all(d[u,v]>0 for u in n for v in n if u!=v)
            yield int(q),int(bid),path,d


def local_frame(d,source,a,b,c):
    """All quantities are in squared-price numerators. The origin is the turn at b."""
    A, B, R = (d[b,i] for i in (a,c,source))
    C = Q(A+B-d[a,c],2)
    p = Q(A+R-d[a,source],2)
    q = Q(B+R-d[c,source],2)
    det = A*B-C*C
    assert det>0 and R>0
    # Project the vector to the source onto the two legs, drawn from b.
    alpha, beta = (B*p-C*q)/det, (A*q-C*p)/det
    residual = R-alpha*p-beta*q
    assert residual>0
    return p,q,alpha,beta,residual/R


def main():
    for opening,bid,path,d in load_prices():
        actual = [7,18,35,52]
        passages = sum(path[i:i+4]==actual for i in range(len(path)-3))
        assert passages==int(opening==97)
        for a,b,c in zip(actual,actual[1:],actual[2:]):
            for source in (5,12,25):
                p,q,alpha,beta,miss = local_frame(d,source,a,b,c)
                # Both projections are positive for every positive pair of leg times.
                assert p>0 and q>0
                if source==5 and opening==97:
                    assert alpha>0 and beta>0
                    angle = degrees(asin(sqrt(miss)))
                    print(bid,"turn",b,"inward coefficients",2*p,2*q,
                          "minimum angle",round(angle,5),"deg; sin^2",miss)
    print("Both comparison homes also give an inward component on every tested ruler.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
