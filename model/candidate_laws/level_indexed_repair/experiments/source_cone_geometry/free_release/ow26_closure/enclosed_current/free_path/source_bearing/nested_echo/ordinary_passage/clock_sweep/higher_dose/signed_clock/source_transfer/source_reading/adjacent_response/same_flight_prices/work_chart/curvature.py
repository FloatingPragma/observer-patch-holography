"""Certify a five-receiver spherical fit and a six-receiver obstruction from signed bids."""
from fractions import Fraction as Q
from functools import lru_cache
import gzip
from itertools import combinations
from math import ceil
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
SITES = (5, 7, 18, 35, 52, 25)
# The first three decimal columns are exact rationals, in inverse squared work units.
CASES = {
    6: ("3.00", "3.134675820", "3.134675823", (7,3,3,3,5)),
    12: ("3.05", "3.146603288", "3.146603292", (7,4,3,3,5)),
    24: ("3.18", "3.282015070", "3.282015074", (7,4,3,3,4)),
}
EPS = Q(1,10**17)


def prices():
    data, roster, *_ = BASE["P"]["P"]["inputs"]()
    archive = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    for site, doors in archive["roster"].items():
        assert int(site) not in roster or roster[int(site)] == doors
        roster[int(site)] = doors
    for bid, book in archive["books"]["97"]["bids"].items():
        issues = {u: BASE["F"]["BASE"]["tickets"](book[str(u)],roster,data["sink"])[1]
                  for u in SITES}
        D = {(u,v): Q(issues[u][u]+issues[v][v]-issues[u][v]-issues[v][u],3*int(bid))
             for u in SITES for v in SITES}
        assert all(D[u,u]==0 for u in SITES) and min(D[u,v] for u,v in combinations(SITES,2))>0
        yield int(bid), D


@lru_cache(maxsize=None)
def f_mid(k,d):
    """Return a rounded rational within EPS of (1−cos√(k d))/k, including k=0."""
    x = k*d
    assert 0 <= x < 10
    term = value = d/2
    for i in range(1,15):
        term *= -x / ((2*i+1)*(2*i+2))
        value += term
    # All terms alternate and decrease. Bound the first omitted term exactly.
    lo = value - abs(term)*x/(31*32)
    rounded = Q((lo*10**18).__floor__(),10**18)
    assert rounded <= lo <= value <= rounded+EPS
    return rounded


def bounded_reduced(D, lo, hi, homes):
    """Loewner lower/upper bounds, using the midpoint and a rational derivative bound."""
    m = (lo+hi)/2
    radius = (hi-lo)/2
    origin, *rim = homes
    M = max(D[i,j] for i in homes for j in homes)
    fi = {i:f_mid(m,D[origin,i]) for i in rim}
    H = [[fi[i]+fi[j]-f_mid(m,D[i,j])-m*fi[i]*fi[j] for j in rim] for i in rim]
    # |F| ≤ M/2, |dF/dk| ≤ M²/24. The row-sum bound turns entry errors
    # into a symmetric operator bound for every curvature in the entire box.
    slope = 3*M*M/8 + hi*M**3/24
    err = len(rim)*(radius*slope + EPS*(3+m*(M+EPS)))
    def side(sign):
        return [[a + (sign*err if i==j else 0) for j,a in enumerate(row)]
                for i,row in enumerate(H)]
    return side(-1),side(1)


def pivots(A):
    """Exact symmetric elimination. Positive pivots certify positive leading minors."""
    result = []
    while A:
        p = A[0][0]
        result.append(p)
        if p <= 0:
            break
        A = [[A[i][j]-A[i][0]*A[0][j]/p for j in range(1,len(A))] for i in range(1,len(A))]
    return result


def certify_interval(D, lo, hi, homes):
    """All boxes cover their parent with no gaps; stop only on strict positivity."""
    todo = [(lo,hi,0)]
    accepted = 0
    while todo:
        a,b,depth = todo.pop()
        lower,_ = bounded_reduced(D,a,b,homes)
        if min(pivots(lower)) > 0:
            accepted += 1
        else:
            assert depth < 22
            mid = (a+b)/2
            todo.extend(((a,mid,depth+1),(mid,b,depth+1)))
    return accepted


def negative_witness(D,cut,weights):
    homes = (25,7,18,35,52)
    terms = Q(sum(v*v for v in weights))
    error = Q(0)
    for (i,u),(j,v) in combinations(enumerate(homes),2):
        coefficient = 2*weights[i]*weights[j]
        terms += coefficient*(1-cut*f_mid(cut,D[u,v]))
        error += coefficient*cut*EPS
    assert min(weights)>0 and terms+error < 0
    return terms+error


def main():
    for bid,D in sorted(prices()):
        cutoff,at_low,at_high,weights = CASES[bid]
        cut, lo, hi = map(Q,(cutoff,at_low,at_high))
        assert 0 < cut < lo < hi and hi*max(D.values()) < 9   # shortest arcs: 3 < π
        homes = SITES[:5]
        # At k=0 this is the four-by-four Euclidean based Gram; at k>0
        # it is the cosine Gram's Schur complement at site 5 divided by k.
        boxes = certify_interval(D,Q(0),cut,homes)
        certify_interval(D,lo,hi,homes[:4])
        left = pivots(bounded_reduced(D,lo,lo,homes)[0])
        right = pivots(bounded_reduced(D,hi,hi,homes)[1])
        assert len(left)==len(right)==4 and min(left)>0 and min(right[:3])>0>right[3]
        # All off-diagonal cosines decrease up to the shortest-arc limit.
        upper = negative_witness(D,cut,weights)
        print("bid",bid,"five-site curvature bracket",(at_low,at_high),
              "positive boxes",boxes,"to",cutoff,"six-site witness ≤",Q(ceil(1000*upper),1000))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
