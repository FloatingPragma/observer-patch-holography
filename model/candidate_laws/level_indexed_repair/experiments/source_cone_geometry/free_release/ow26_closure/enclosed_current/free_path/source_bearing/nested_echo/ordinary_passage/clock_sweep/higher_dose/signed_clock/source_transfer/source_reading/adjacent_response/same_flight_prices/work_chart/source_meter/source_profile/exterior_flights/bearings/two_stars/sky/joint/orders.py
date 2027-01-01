"""Test what is lost by retaining just purchase totals and the next pulse."""
from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE/"read.py"))
S, OUT, IN, WEIGHT = (R[k] for k in ("S","OUT","IN","WEIGHT"))


def senders(arm, h, roster):
    return tuple(roster[str(h)][1][c-3] for c in bytes.fromhex(arm["books"].get(str(h),"")) if c >= 3)


def audit(row, arms, loads, roster):
    # The last arm spreads all the grants.
    old = S["booked"](arms[-1]["books"], roster)
    original = arms[-1]["pulse"]
    for arm, (x,y) in zip(arms,loads,strict=True):
        grants = Counter({18:x*8, 9:y*8})
        for h, m, blocks in zip(IN, (x,y), loads[0]):
            grants.update({t:(blocks-m)*k for t,k in zip(OUT,WEIGHT[h])})
        assert sorted(arm["grants"]) == sorted([i,sum(row["dates"][str(i)]),q]
                                               for i,q in grants.items() if q)
        issued = S["booked"](arm["books"],roster)
        extra = Counter({(h,j):n for h,n in ((18,3*x+y), (9,x+3*y))
                         for j in roster[str(h)][0]})
        assert issued == old+extra
        pulse = arm["pulse"]
        S["booked"](pulse["books"], roster)
        assert pulse["books"] == original["books"]
        assert pulse["grant"] == [20,sum(row["dates"]["20"])+len(arm["books"]["20"])//2,1]
        assert pulse["credit18"] == row["dates"]["18"][0]+sum(
            len(senders(a,18,roster)) for a in (arm,pulse))
        assert pulse["credit18"]-original["credit18"] == x+3*y
        assert pulse["grant"][1]-original["grant"][1] == x+3*y
        assert len(senders(arm,9,roster))-len(senders(arms[-1],9,roster)) == 3*x+y


def decode(pair, third):
    # Retrospective, simultaneous blocks only. Preparation label is hidden.
    assert third in (22,24)
    y = int(third==22)
    x = {(7,29):1, (33,7):1, (7,7):0, (7,33):1-y}[pair]
    return x,y


def check():
    data, held = (S["read"](HERE/file) for file in ("books.json.gz","second.json.gz"))
    archive = S["read"](HERE.parent/"held.json.gz")
    roster = archive["roster"]
    assert set(data)==set(held)==set(archive["cases"])
    correct = [0,0]
    for name,row in data.items():
        right = name == S["P"]["RIGHT"]
        assert [row["dates"][str(h)][0] for h in IN] == ([56,31] if right else [54,30])
        for m,case in enumerate((row["tests"],held[name]),1):
            for j,h in enumerate(IN):
                arms = case[str(h)]
                audit(row,arms,[(m*(1-j),m*j),(0,0)],roster)
                if h == 18:
                    observed = [senders(a,16,roster)[:2] for a in arms]
                    expected = [(33,7),(7,33)] if right else [(7,29),(7,7)]
                else:
                    observed = [senders(a,11,roster)[2] for a in arms]
                    expected = [22,24]
                if m == 1:
                    assert observed == expected
                else:
                    print(name,h,"doubled",observed,"forecast",expected)
                    correct[j] += sum(a==b for a,b in zip(observed,expected))
        arms = held[name]["both"]
        loads = list(product((1,0),repeat=2))
        audit(row,arms,loads,roster)
        for a, label in zip(arms,loads,strict=True):
            x,y = decode(senders(a,16,roster)[:2], senders(a,11,roster)[2])
            assert (x,y) == label
            assert row["dates"]["20"][0]+len(senders(a,20,roster)) == 32+x+3*y
            assert senders(a["pulse"],9,roster) == (20,)
            assert row["dates"]["9"][0]+len(senders(a,9,roster))+1 == 51+3*x+y
            assert senders(a["pulse"],18,roster) == ()
            assert a["pulse"]["credit18"] == 75+x+3*y
        for m,n in ((1,3),(2,2)):
            assert len({(senders(a,16,roster)[:m],senders(a,11,roster)[:n]) for a in arms}) < 4
        if right:
            assert senders(arms[1],16,roster)[:2] == senders(arms[2],16,roster)[:2]
        assert all(senders(a,11,roster)[2] == (22 if y else 24)
                   for a,(_,y) in zip(arms,loads))
    assert correct == [5,3]
    print("Doubled",correct,"of six each. All twelve pooled comparisons recover both choices.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
