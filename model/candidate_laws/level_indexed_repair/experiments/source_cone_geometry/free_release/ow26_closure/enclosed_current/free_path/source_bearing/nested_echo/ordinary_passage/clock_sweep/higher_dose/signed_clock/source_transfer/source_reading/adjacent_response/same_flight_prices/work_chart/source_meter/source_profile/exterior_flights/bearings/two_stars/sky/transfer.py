"""Check the later dates and the frozen angular tolerances against unbroken flights."""
from pathlib import Path
from runpy import run_path
from math import degrees, acos, sqrt
from itertools import combinations

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE/"read.py"))
R, P = S["R"], S["P"]
PAIRS = tuple(combinations(S["HOMES"],2))


def compare(sales, roster):
    for u in S["HOMES"]:
        S["verify_sale"](sales,u,2880,roster)
    d = [R["squared"](sales,u,v,2880) for u,v in PAIRS]
    a,b,c,d01,d02,d12 = d
    m = [[a,(a+b-d01)/2,(a+c-d02)/2],
         [(a+b-d01)/2,b,(b+c-d12)/2],
         [(a+c-d02)/2,(b+c-d12)/2,c]]
    assert P["positive"](m)
    angle = [degrees(acos(m[i][2]/sqrt(m[i][i]*c))) for i in (0,1)]
    return d,angle


def check():
    old = S["read"](HERE/"sky.json.gz")
    data = S["read"](HERE/"transfer.json.gz")
    history = S["read"](HERE.parent/"repeated/books.json.gz")
    roster = old["roster"]
    assert set(data) == set(old["cases"])
    ledger = {}
    counts, drifts = [], []
    for name in (P["LEFT"],P["RIGHT"],P["ROUTED"]):
        row = old["cases"][name]
        initial = row["sales"]["2880"]
        d, start = compare(initial,roster)
        # The grant version counts that buyer's own entries at the cut.
        versions = {u:initial[str(u)]["grant"][1]-len(row["prefix"].get(str(u),""))//2
                    for u in S["HOMES"]}
        train = history["pairs"][name]["train"]
        t = train["opening18"]
        assert set(data[name]) == {"58","64","65"}
        for j, shot in enumerate(train["shots"][:8]):
            if j in (1,6,7):
                point = {1:58,6:64,7:65}[j]
                assert t+1 == point
                case = data[name][str(point)]
                prefix, blank = case["prefix"], case["blank"]
                assert set(prefix)|set(blank) == set(shot["books"])
                assert all(prefix.get(u,"")+blank.get(u,"") == book
                           for u,book in shot["books"].items())
                seen = S["booked"](prefix,roster)
                assert [(u,n) for (u,v),n in seen.items() if v == 18] == [(7 if j==6 else 9,1)]
                for h in S["HOMES"]:
                    assert case["sales"][str(h)]["grant"][1] == versions[h]+len(prefix.get(str(h),""))//2
                ranges, angles = compare(case["sales"],roster)
                ledger[name,point] = ranges, angles
                delta = [8640*(x-y) for x,y in zip(ranges,d)]
                assert all(x.denominator == 1 for x in delta)
                counts.extend(map(abs, delta))
                drifts.extend(abs(x-y) for x,y in zip(angles,start))
                assert angles[1] < angles[0]
                print(name,point, list(map(int,delta)), [round(x,5) for x in angles],
                      [round(x-y,5) for x,y in zip(angles,start)])
            for h in versions:
                versions[h] += len(shot["books"].get(str(h),""))//2
            t += sum(op>=3 for op in bytes.fromhex(shot["books"].get("18","")))
            assert t == shot["credit18"]
    assert len(counts) == 54 and max(counts) == 5 <= 6
    assert len(drifts) == 18 and 0.0165 < max(drifts) < 0.0166 < 0.2
    for point in (58,64,65):
        left, right = (ledger[name,point] for name in (P["LEFT"],P["RIGHT"]))
        assert left[1] == right[1]
        gap = [8640*(x-y) for x,y in zip(left[0],right[0])]
        assert gap == [0,0,0,int(point == 58),0,0]  # Only 7 to 35 changes.
        assert ledger[P["LEFT"],point] == ledger[P["ROUTED"],point]
        assert abs(ledger[P["LEFT"],point][1][0]-ledger[P["RIGHT"],point][1][0]) <= 0.2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
