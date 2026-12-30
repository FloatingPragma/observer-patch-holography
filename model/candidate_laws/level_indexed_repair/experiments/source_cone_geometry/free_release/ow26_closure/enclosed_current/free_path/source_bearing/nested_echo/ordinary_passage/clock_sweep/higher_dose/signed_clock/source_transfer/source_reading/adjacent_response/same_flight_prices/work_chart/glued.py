"""Construct two closed piecewise Euclidean three-manifold accounts of all 36 q97 work ranges."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BOOK = run_path(str(HERE.parent / "turnbacks/read.py"))
EPS = Q(1,16)  # octahedron inradius in the selected work unit
HOMES = (5,7,12,16,18,25,33,35,52)
OCTANTS = tuple(product((-1,1),repeat=3))


def measurements():
    price_book = BOOK["read"](HERE.parent / "books.json.gz")
    extra = BOOK["read"](HERE.parent / "turnbacks/books.json.gz")
    flights = BOOK["read"](HERE.parents[1] / "books.json.gz")
    data,roster,*_ = BOOK["P"]["P"]["P"]["inputs"]()
    for archive in (price_book,extra):
        for u,row in archive["roster"].items():
            assert int(u) not in roster or roster[int(u)]==row
            roster[int(u)] = row
    walk,_ = BOOK["F"]["P"]["FREE_READ"]["recorded_route"](
        12,flights["97"]["12-14"]["12"],roster,data["sink"])
    assert sum(walk[i:i+4]==[7,18,35,52] for i in range(len(walk)-3))==1
    for prev,home,nxt in ((7,18,35),(18,35,52)):
        contact = roster[home]
        first = bytes.fromhex(data["panels"]["97"]["source"][str(home)])[0]
        assert 3 <= first < 6 and contact[1][first-3] == prev and nxt in contact[0]
        assert all(5 not in row and 25 not in row for row in contact)
    for bid in (6,12,24):
        a = price_book["books"]["97"]["bids"][str(bid)]
        b = extra["books"][str(bid)]
        assert not (a.keys() & b.keys())
        N = {int(site):BOOK["F"]["BASE"]["tickets"](journal,roster,data["sink"])[1]
             for site,journal in (a|b).items()}
        assert set(N)==set(HOMES)
        squared = {(u,v):Q(N[u][u]+N[v][v]-N[u][v]-N[v][u],3*bid)
                   for u,v in combinations(HOMES,2)}
        yield bid,squared


def sqrt_bounds(square):
    den = 10**10
    n = isqrt((square*den**2).__floor__())
    lo,hi = Q(n,den),Q(n+1,den)
    assert lo*lo<=square<hi*hi
    return lo,hi


def distances(squared):
    bounds = {ij:sqrt_bounds(d) for ij,d in squared.items()}
    def pair(i,j):
        return bounds[tuple(sorted((i,j)))]
    slack = min(pair(i,k)[0]+pair(k,j)[0]-pair(i,j)[1]
                for i,j in combinations(HOMES,2) for k in HOMES if k not in (i,j))
    least_handle = min(x for x,_ in bounds.values())-2*EPS
    assert least_handle>0 and slack>2*EPS
    total = tuple(sum(v[side]-2*EPS for v in bounds.values()) for side in (0,1))
    return slack,total


def line_error(bounds_squared):
    """In a length interval or circle some triple of four points has zero slack."""
    sites = (16, 18, 25, 52)
    bounds = {edge: sqrt_bounds(bounds_squared[edge]) for edge in combinations(sites, 2)}
    def pair(u, v):
        return bounds[tuple(sorted((u, v)))]
    slack = min(pair(i, k)[0] + pair(k, j)[0] - pair(i, j)[1]
                for i, j in combinations(sites, 2) for k in sites if k not in (i, j))
    return slack / 3


def atlas(inward):
    """Eight different priced destinations per centre; each receives its own face."""
    labels = {u:dict(zip((v for v in HOMES if v!=u),OCTANTS,strict=True)) for u in HOMES}
    for a,b,c in ((7,18,35),(18,35,52)):
        order = {a:(1,1,1), c:(1,-1,-1), 5:(1,1,-1), 25:(-1,-1,1)}
        if not inward:
            order[5],order[25] = order[25],order[5]
        free = sorted(set(OCTANTS)-set(order.values()))
        remaining = [v for v in HOMES if v!=b and v not in order]
        order.update(zip(remaining,free,strict=True))
        labels[b] = order
    assert all(len(row)==len(set(row.values()))==8 and set(row)==set(HOMES)-{u}
               for u,row in labels.items())
    return labels


def tangent_checks():
    forward,backward = atlas(True),atlas(False)
    def dot(x,y):
        return Q(sum(a*b for a,b in zip(x,y,strict=True)),3)
    for a,b,c in ((7,18,35),(18,35,52)):
        inward,outward = forward[b],backward[b]
        assert all(inward[v]==outward[v] for v in inward if v not in (5,25))
        assert inward[5]==tuple(-x for x in outward[5])
        assert [dot(inward[j],inward[5]) for j in (a,c)] == [Q(1,3)]*2
        assert [dot(outward[j],outward[5]) for j in (a,c)] == [Q(-1,3)]*2
        assert dot(inward[a],inward[c])==Q(-1,3)


def volume_interval(axial, fraction):
    # Each undoubled octahedron has volume 4√3 ε³. Its whole triangular
    # face has area (3√3/2) ε², of which the mouth occupies fraction².
    rt = sqrt_bounds(Q(3))
    return tuple(rt[i]*(72*EPS**3 + 3*EPS**2*fraction**2*axial[i]) for i in (0,1))


def decimal_bounds(v):
    # Outward rounding to six decimal places for the published table.
    den=10**6
    return ((v[0]*den).__floor__(),(v[1]*den).__ceil__())


def main():
    tangent_checks()
    for bid,squared in measurements():
        assert len(squared)==36
        error = line_error(squared)
        threshold = {6: Q(3018,10000), 12: Q(3116,10000), 24: Q(3098,10000)}[bid]
        assert error > threshold
        print("one-dimensional fit must change at least one of six ranges by more than", threshold)
        slack,axial = distances(squared)
        shift = EPS / 16
        # The quarter-side triangular aperture has inradius EPS/(4 sqrt(2)).
        assert 32 * shift**2 < EPS**2 and 2 * shift < slack - 2 * EPS
        for home in (18, 35):
            lo, hi = sqrt_bounds(squared[5, home])
            contrast = (4 * lo * shift / 3, 4 * hi * shift / 3)
            print("home", home, "opposite squared-distance contrasts of magnitude in",
                  decimal_bounds(contrast), "millionths")
        half,quarter = [volume_interval(axial,s) for s in (Q(1,2),Q(1,4))]
        assert quarter[1] < half[0]
        print("bid",bid,"minimum triangle slack >",Q((1000*slack).__floor__(),1000),
              "double volumes at 1/2 and 1/4 mouth sides (millionths)",
              decimal_bounds(half),decimal_bounds(quarter))
    print("Both turns on both atlases carry source projections ±(incoming speed + outgoing speed)/3.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
