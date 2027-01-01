"""Freeze forecasts from two books, then open the other columns."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from math import acos, degrees, sqrt
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE.parent/"read.py"))
OUT, IN = (7, 35, 20, 2), (18, 9)
ALL = OUT + IN
FACES = dict(zip(OUT, (18,18,9,9)))
N = 4320
U = 3*N
WEIGHT = {18:(3,3,1,1), 9:(1,1,3,3)}
PAIRS = sorted(combinations(ALL, 2), key=lambda ij: ij[1] in IN)


def squared(columns, labels):
    return {(i,j):columns[i][i]-columns[j][i]+columns[j][j]-columns[i][j]
            for i,j in combinations(labels,2)}


def positive(d, labels, tol):
    # Every Gram entry moves by at most 3 tol / 2. Subtract a row sum bound.
    t = labels[-1]
    m = len(labels)-1
    a = [[Q(d[i,t]+d[j,t]-d.get((i,j),d.get((j,i),0)),2)
          - (Q(3*m*tol,2) if i==j else 0) for j in labels[:-1]] for i in labels[:-1]]
    while a:
        assert a[0][0] > 0
        a = [[x-a[i][0]*a[0][j]/a[0][0] for j,x in enumerate(row) if j]
             for i,row in enumerate(a) if i]


def currents(words, roster):
    paid, net = {}, {}
    for i,h in FACES.items():
        door, incoming = roster[str(h)]
        w = bytes.fromhex(words[str(h)])
        a = w.count(3+incoming.index(i))
        paid[i] = 3*a
        net[i] = a-w.count(door.index(i))
    return paid, net


def forecast(books, blank, roster):
    _, offset = currents(blank, roster)
    cols, flows = {}, {}
    for buyer in OUT:
        cols[buyer], raw = currents(books[buyer], roster)
        flows[buyer] = [raw[i]-offset[i] for i in OUT]
        assert sum(flows[buyer]) == 0
    a,b,c = (flows[i] for i in OUT[:3])
    det = sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))
    assert det
    print("Net changes",flows,"minor",det)
    d = squared(cols, OUT)
    positive(d, OUT, 4)
    w = {i:[8*int(i==j) for j in OUT] for i in OUT}
    w.update(WEIGHT)
    guess = {}
    for i,j in PAIRS:
        v = dict(zip(OUT,[a-b for a,b in zip(w[i],w[j])]))
        guess[i,j] = -Q(sum(v[k]*v[l]*x for (k,l),x in d.items()),64)
    return guess


def correction(i,j):
    return (0 if j in OUT else (U//2 if i in IN else 3*U//8))


def actual(row, roster):
    cols = {}
    for buyer in ALL:
        sale = row["sales"][str(buyer)]
        assert sale["grants"] == [[buyer,sum(row["dates"][str(buyer)]),N]]
        cols[buyer] = {}
        for h in ALL:
            s = str(h)
            word = bytes.fromhex(sale["books"][s])
            assert all(x < 6 for x in word)
            issues = [x for x in word if x < 3]
            assert all((i+1)%3 == j for i,j in zip(issues,issues[1:]))
            assert [word.count(i) for i in range(3)] == sale["counts"][s]
            for k,t in enumerate(roster[s][1]):
                link = roster[str(t)][0].index(h)
                assert word.count(3+k) == sale["counts"][str(t)][link]
            assert 2*len(issues)-len(word) == (N if h==buyer else 0)+(h==18)
            cols[buyer][h] = len(issues)
    return squared(cols, ALL)


def compare(row, blank, roster):
    train = {i:{str(h):row["sales"][str(i)]["books"][str(h)] for h in IN} for i in OUT}
    p = forecast(train, blank, roster)
    pred = {ij:p[ij]+correction(*ij) for ij in PAIRS}
    d = actual(row, roster)
    err = [d[k]-pred[k] for k in PAIRS]
    print("Measured",[d[k] for k in PAIRS])
    print("Observed minus predicted",list(map(float,err)))
    assert max(map(abs,err[:6])) == 3
    assert max(map(abs,err[6:])) <= Q(65,64) < 24
    assert all(abs(d[k]-p[k]) > 24 for k in PAIRS if k[1] in IN)
    positive(d, ALL, 24)
    for label, chart in (("remote",p),("all purchases",d)):
        b = chart[18,9]
        angles = []
        for i in [7,35]:
            a = chart[i,18]
            cos = (a+b-chart[i,9])/(2*sqrt(a*b))
            angles.append(round(degrees(acos(cos)),3))
        print(label,"angles to 9",angles)
    print("Forecast",[float(pred[k]) for k in PAIRS[6:]])
    return d


def check():
    old = S["read"](HERE.parent/"held.json.gz")
    data = S["read"](HERE/"books.json.gz")
    assert set(data) == set(old["cases"]) and len(data)==3
    for name,row in data.items():
        print(name,row["dates"])
        compare(row, old["cases"][name]["blank"], old["roster"])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
