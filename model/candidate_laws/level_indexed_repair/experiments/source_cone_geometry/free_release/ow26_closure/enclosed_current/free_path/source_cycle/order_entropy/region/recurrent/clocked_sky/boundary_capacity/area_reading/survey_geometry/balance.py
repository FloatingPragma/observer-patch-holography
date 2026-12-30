"""Compare the independently read conditional section areas and regional entropy on a fixed-volume drive."""
from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from math import log, prod, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
GEOMETRY = run_path(str(HERE / "read.py"))
SPEC = GEOMETRY["SPEC"]
REC, SITES = SPEC["REC"], SPEC["SITES"]
# Squared readings certified from signed paths and all principal minors.
V2 = (Q(1,324), Q(1,108), Q(1,756), Q(1,108))
A2 = (Q(1,36), Q(1,12), Q(1,84), Q(1,24))


def census(path, length, weights, panel):
    archive = json.loads(gzip.decompress(path.read_bytes()))
    warm = len(SPEC["F"]["LAB"]["WARM"])
    records = list(GEOMETRY["routes"](panel,archive))
    opening = records[warm-1][2]
    records = records[warm:warm+length]
    funding = Counter()
    local = {0: Counter(), 1: Counter()}
    outer = {0: Counter(), 1: Counter()}
    for route, mark, closing in records:
        payer = route[0]
        funding[opening,payer] += 1
        opening = closing
        if mark[0] == 33:
            local[mark[1]][payer,closing[:2]] += 1
            outer[mark[1]][closing[3]] += 1
    assert len(funding) == 216 and local[0] == local[1]
    # These archived pair calendars spend each payer weight sum(weights)
    # times at each recurrent state, unlike the two short edge calendars.
    assert all(n == sum(weights)*weights[SITES.index(u)] for (_,u),n in funding.items())
    normalized = Counter()
    for (u,inside), n in local[0].items():
        count,remainder = divmod(n, sum(weights)*weights[SITES.index(u)])
        assert not remainder
        normalized[u,inside] = count
    marks = local[0].total()
    assert Q(marks, length) == Q(1,6)
    assert outer[0] == outer[1]
    return local[0], normalized, tuple(Q(outer[0][i],marks) for i in range(3))


def reading(rows):
    total = rows.total()
    q = tuple(Q(sum(n for (payer,_),n in rows.items() if payer == u),total) for u in SITES)
    volume_law, inner = Counter(), Counter()
    for i,class_probability in enumerate(q):
        volume_law[V2[i]] += class_probability
    for (_,pair), n in rows.items():
        inner[pair] += Q(n,total)
    return q, volume_law, inner


def main():
    panel = SPEC["R"]["load"](REC.parents[2]/"books.json.gz")["2026/1"]
    sky = REC/"clocked_sky"
    base, reference, outside0 = census(sky/"continuous/books.json.gz",54*4**2,(1,1,1,1),panel)
    held, calibrated, outside1 = census(sky/"boundary_capacity/fixed-books.json.gz",54*8**2,(2,3,2,1),panel)
    assert reference == calibrated
    assert outside0 == (Q(1,3),)*3 and outside1 == (Q(22,72), Q(25,72), Q(25,72))
    q0, volume0, inner0 = reading(base)
    q1, volume1, inner1 = reading(held)
    assert tuple(b-a for a,b in zip(q0,q1,strict=True)) == (0,Q(1,24),0,-Q(1,24))
    assert volume0 == volume1
    # Exact interior response per unit marked probability transferred from 65 to 7.
    d = {pair: Q(calibrated[7,pair]-calibrated[65,pair],3) for pair in inner0}
    assert {k:v for k,v in d.items() if v} == {(0,0):-Q(1,3),(0,1):-Q(1,3),(0,2):Q(2,3)}
    assert all(inner1[k] == inner0[k]+delta/24 for k,delta in d.items())
    assert inner0[0,0] == inner0[0,1] == Q(7,36) and inner0[0,2] == Q(10,36)
    a7,a65 = sqrt(A2[1]),sqrt(A2[3])
    eta = Q(2,3)*log(10/7)/(a7-a65)
    dh = sum(-float(p)*log(p) for p in inner1.values()) - sum(-float(p)*log(p) for p in inner0.values())
    kl = sum(float(p)*log(p/inner0[k]) for k,p in inner1.items())
    assert abs(dh+eta*(a7-a65)/24+kl) < 1e-14

    # Fixed mean volume and clock frequency leave only the 7/65 transfer.
    # The other possible volume-preserving substitution has a donor-33
    # fraction a between 1/2 and 7/9; equal clock frequency requires 7/9.
    assert Q(1,11)**2 < V2[1] < Q(1,10)**2
    assert Q(1,28)**2 < V2[2] < Q(1,27)**2
    assert Q(1,11)+Q(1,28) > Q(2,18)
    assert Q(2,10)+Q(7,27) < Q(9,18)
    assert all(A2[i] == 9*V2[i] for i in (0,1,2))
    assert Q(1,9)-Q(1,3) == Q(7,9)*(Q(1,21)-Q(1,3))

    # The expected surprisals L(u) of each donor under the *balanced*
    # marginal give the entropy derivative. L33 + L7 > 2 L0 follows
    # from comparing the exact products of inverse probabilities below.
    ng = [sum(n for (v,_),n in reference.items() if v == u) for u in SITES]
    assert ng == [9,3,21,3]
    def powered(u):
        return prod((1/inner0[k])**(n*(63//ng[SITES.index(u)]))
                    for (v,k),n in reference.items() if v == u)
    assert powered(65) == powered(0) > powered(7)
    assert powered(33)*powered(7) > powered(0)**2
    vol = tuple(map(sqrt,V2))
    a = (vol[1]-vol[0])/(vol[1]-vol[2])
    slope = (a*log(powered(33))+(1-a)*log(powered(7))-log(powered(0)))/63
    print("Fixed volume distribution and mark fraction: entropy change",dh,"nats; area change",(a7-a65)/24)
    print("Information / area slope normalization",eta,"; fixed-volume-only control entropy slope",slope)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
