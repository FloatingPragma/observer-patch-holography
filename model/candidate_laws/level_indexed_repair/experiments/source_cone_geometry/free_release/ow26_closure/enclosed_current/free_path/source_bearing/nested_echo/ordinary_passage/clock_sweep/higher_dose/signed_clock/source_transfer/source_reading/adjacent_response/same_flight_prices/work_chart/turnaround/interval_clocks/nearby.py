"""Transfer a previously fixed two-contact clock to the complete paired receiver records."""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE/"read.py"))
RATE = Fraction(6,5)


def nearby(home, roster, sink):
    neighbours = set(roster[home][0])-{sink}
    second = {v for n in neighbours for v in roster[n][0]}
    return (neighbours | second) - {sink,home}


def samples(home, group, walk):
    total = 0
    series = []
    for position, visitor in enumerate(walk[1:],1):
        total += visitor in group
        if visitor==home:
            series.append((position,total))
    assert all(b>a for (_,a),(_,b) in zip(series,series[1:]))
    return series


def rate_limits(left, right):
    # An offset h must exceed every x-k*y when left was first, and be
    # below every x-k*y when right was first. Eliminate that one offset.
    before = [(x,y) for i,x in left for j,y in right if i<j]
    after = [(x,y) for i,x in left for j,y in right if j<i]
    lower, upper = [], []
    for x,y in before:
        for u,v in after:
            if y==v:
                assert x<u
            elif y>v:
                lower.append(Fraction(x-u,y-v))
            else:
                upper.append(Fraction(x-u,y-v))
    return max([Fraction(0), *lower]), min(upper)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = R["load"](HERE/"books.json.gz")
    _,_,roster,sink,_ = R["F"]["F"]["PRIOR"]["input_opening"]()
    R["register"](roster,data["enrolled"])
    groups = {u:nearby(u,roster,sink) for u in (0,16)}
    for trial in data["trials"]:
        walk,_ = R["ROUTE"](7,trial["flight"],roster,sink)
        a,b = (samples(u,groups[u],walk) for u in (0,16))
        for home,group in groups.items():
            for member in group:
                words = bytes.fromhex(trial["flight"].get(str(member),""))
                assert sum(op>=3 for op in words)==walk[1:].count(member)
        low, high = rate_limits(a[:4],b[:4])
        assert low < RATE < high and low < 1 < high
        full = rate_limits(a,b)
        expected = ((Fraction(10,9),Fraction(15,17)) if trial["funding"]["12"]==6 else
                    (Fraction(4,3),Fraction(13,17)))
        assert full==expected and full[0]>=full[1]
        for name, (lo,hi) in (("first four each",(low,high)), ("complete",full)):
            print("At 12 funded",trial["funding"]["12"],name,"requires",lo,"< k <",hi)


if __name__=="__main__":
    main()
