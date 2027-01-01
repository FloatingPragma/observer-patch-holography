"""Read four paid columns, two controlled circuits and the original free path."""
from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from math import acos, degrees, isqrt, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE/"radial.py"))
P = R["P"]
PAIRS, AXES = R["PAIRS"], R["AXES"]
HOMES = (18,*AXES)
RINGS = ((18,9,20,39,60,87,58,85,114,83,56,35),
         (18,9,2,11,22,39,60,87,58,37,56,35))


def read(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def booked(books, roster):
    sent, received = Counter(), Counter()
    for h, word in books.items():
        for x in bytes.fromhex(word):
            assert 0 <= x < 6
            j = roster[h][x//3][x%3]
            if x < 3:
                sent[int(h),j] += 1
            else:
                received[j,int(h)] += 1
    assert sent == received
    return sent


def appearance(row, label, first, roster):
    call = first["pairs"][label]["7/20"]
    target = call["shots"][0]["books"]
    path = [7]
    sends = {}
    for h, word in row["prefix"].items():
        assert word + row["blank"].get(h, "") == target[h]
    for h, word in target.items():
        assert row["prefix"].get(h,"")+row["blank"].get(h,"") == word
        sends[int(h)] = [roster[h][0][i] for i in bytes.fromhex(word) if i < 3]
    assert set(row["blank"]) <= set(target)
    booked(target, roster)
    while sends.get(path[-1]):
        path.append(sends[path[-1]].pop(0))
    assert not any(sends.values())
    assert sum(booked(row["prefix"], roster).values()) == path.index(18)
    assert call["opening18"]+1 == (56 if label == P["RIGHT"] else 54)
    if label == P["RIGHT"]:
        assert path[20:22] == [35,18] and path.index(18) == 21
    else:
        assert path[:9] == [7,16,7,18,9,18,7,0,7]
        assert [j for j,h in enumerate(path) if h == 18][:3] == [3,5,29]
        assert path[28] == 35
    return path


def ring_check(cases, roster):
    # A whole turn sends one ticket to each neighbour. No others may issue.
    turns = (322,123,47,18,7,3,2,3,7,18,47,123)
    assert [3*x-turns[(i-1)%12]-turns[(i+1)%12] for i,x in enumerate(turns)] == [720]+[0]*11
    for j, (ring, arm) in enumerate(zip(RINGS, cases, strict=True)):
        for i,h in enumerate(ring):
            assert set(roster[str(h)][0]) & set(ring) == {ring[i-1], ring[(i+1)%12]}
        assert arm["58"]["runs"][0] == arm["60"]["runs"][0]
        for buyer in (58,60):
            data = arm[str(buyer)]
            assert not data["fills"]
            warm, held = data["runs"]
            first = booked(warm, roster)
            last = booked(held, roster)
            assert {u for u,v in first} == {u for u,v in last} == set(ring)
            for i, u in enumerate(ring):
                n = sum(c for (a,b), c in first.items() if a == u)
                assert n == (720 if u == 18 else 0)+sum(c for (a,b),c in first.items() if b == u)
                issues = [x for x in bytes.fromhex(warm[str(u)]+held[str(u)]) if x < 3]
                assert all((a+1)%3 == b for a,b in zip(issues,issues[1:]))
                for v in roster[str(u)][0]:
                    assert last[u,v] == turns[(i-ring.index(buyer))%12]
            assert sum(n for (u,v),n in last.items() if v == 18) == ((6,21),(21,6))[j][buyer==60]


def verify_sale(case, buyer, q, roster):
    row = case[str(buyer)]
    assert row["grant"][::2] == [buyer,q]
    # Check the actual incoming counts against the supplying contacts.
    for h in HOMES:
        words = bytes.fromhex(row["books"][str(h)])
        assert all(x < 6 for x in words)
        issues = [x for x in words if x < 3]
        assert all((x+1)%3 == y for x,y in zip(issues,issues[1:]))
        assert [words.count(i) for i in range(3)] == row["counts"][str(h)]
        for i,u in enumerate(roster[str(h)][1]):
            k = roster[str(u)][0].index(h)
            assert words.count(i+3) == row["counts"][str(u)][k]
        assert 2*len(issues)-len(words) == (q if h == buyer else 0)+(h == 18)


def time_floor(r0, r1, transverse):
    den = 10**10
    terms = [r0]*3+[r1,transverse]
    lo = sum(isqrt(x.numerator*den**2//x.denominator) for x in terms)
    return Q(lo,den), Q(lo+5,den)


def survey(sales, q, roster):
    for buyer in HOMES:
        verify_sale(sales, buyer, q, roster)
    r = [R["squared"](sales,18,i,q) for i in AXES]
    c = R["forecast"](r)
    pred = r[0]+r[1]-2*c[0][1]
    if q == 5760:
        # Compare the two cosines across the entire six-count forecast band.
        e = Q(6,6*q)
        assert c[0][2] > e and c[1][2] > e
        assert (c[0][2]+e)**2*r[1] < (c[1][2]-e)**2*r[0]
        assert time_floor(*r[:2],pred-2*e)[0] > Q(431121,100000)
        assert time_floor(*r[:2],pred+2*e)[1] < Q(431157,100000)
    measured = [line.copy() for line in c]
    differences = []
    for i,j in PAIRS:
        d = R["squared"](sales,AXES[i],AXES[j],q)
        measured[i][j] = measured[j][i] = (r[i]+r[j]-d)/2
        differences.append(6*q*(c[i][j]-measured[i][j]))
    assert P["positive"](measured)
    assert all(measured[i][j] > 0 for i,j in PAIRS)
    assert measured[0][2]**2*r[1] < measured[1][2]**2*r[0]
    if q == 5760:
        assert max(map(abs,differences)) <= 6
        assert differences == [1,0,-2]
        assert [3*q*x for x in r] == [11913,11441,11913]
        assert [3*q*R["squared"](sales,AXES[i],AXES[j],q) for i,j in PAIRS] == [17516,18931,17513]
        a,b = time_floor(*r[:2],pred+differences[0]/(3*q))
        assert Q(4311418,1000000) < a < b < Q(4311419,1000000)
    cosines = [measured[i][2]**2/(r[i]*r[2]) for i in (0,1)]
    print(q, [round(degrees(acos(sqrt(x))),6) for x in cosines], list(map(int,differences)))
    return measured, cosines


def check():
    first = read(HERE.parent/"books.json.gz")
    old, held = [read(HERE/f) for f in ("sky.json.gz","held.json.gz")]
    roster = old["roster"]
    assert held["roster"] == roster and old["sink"] == held["sink"] == len(roster)
    assert all(roster[u] == entry for u,entry in first["roster"].items())
    assert len(old["cases"]) == len(held["cases"]) == 3
    rows = {}
    for label in (P["LEFT"], P["RIGHT"], P["ROUTED"]):
        row = old["cases"][label]
        extra = held["cases"][label]
        assert all(row[k] == extra[k] for k in ("prefix","blank","rings"))
        appearance(row,label,first,roster)
        ring_check(row["rings"],roster)
        for q in (40,720,2880,5760):
            sales = (extra if q == 5760 else row)["sales"][str(q)]
            rows[label,q] = survey(sales,q,roster)
    for q in (40,720,2880,5760):
        a, b, control = (rows[label,q] for label in (P["LEFT"], P["RIGHT"], P["ROUTED"]))
        assert a == control
        assert a[1][0] < b[1][1]
        if q == 5760:
            assert a == b
    print("All nine held comparisons, three direction surveys and both mounting controls pass.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
