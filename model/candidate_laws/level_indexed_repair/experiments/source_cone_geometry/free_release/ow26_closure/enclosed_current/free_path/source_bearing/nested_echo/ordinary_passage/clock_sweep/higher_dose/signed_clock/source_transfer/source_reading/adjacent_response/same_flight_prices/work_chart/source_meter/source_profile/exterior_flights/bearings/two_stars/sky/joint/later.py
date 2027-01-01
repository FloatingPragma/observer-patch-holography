"""Hold the decoder fixed, report missed forecasts and compare clock offsets."""
from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
O = run_path(str(HERE/"orders.py"))
S, senders = O["S"], O["senders"]


def check():
    old = S["read"](HERE.parent/"held.json.gz")
    roster = old["roster"]
    data = S["read"](HERE/"later.json.gz")
    assert set(data)==set(old["cases"])
    labels = list(product((1,0),repeat=2))
    summary = Counter()
    first = S["read"](HERE/"second.json.gz")
    pooled = [first[name]["both"] for name in data]
    for name, group in data.items():
        assert set(group) == {"58","64","65"}
        for date, row in group.items():
            assert row["dates"]["18"][0] == int(date)
            arms = row["arms"]
            pooled.append(arms)
            O["audit"](row,arms,labels,roster)
            base = arms[-1]
            expected = {"58":(34,33,52), "64":(39,38,57), "65":(40,39,None)}[date]
            start = row["dates"]["9"][0]
            launch = row["dates"]["20"][0]+len(senders(base,20,roster))
            arrival = start+len(senders(base,9,roster))+1 if senders(base["pulse"],9,roster) else None
            assert (start,launch,arrival) == expected
            readings = []
            keys = set()
            for a, (x,y) in zip(arms,labels,strict=True):
                for h,k in ((18,x+3*y),(20,x+3*y),(9,3*x+y),(7,3*x+y)):
                    assert len(senders(a,h,roster))-len(senders(base,h,roster)) == k
                pulse = senders(a["pulse"],9,roster)
                summary["arrivals" if pulse else "absent"] += 1
                if pulse:
                    def first(b):
                        return row["dates"]["9"][0]+len(senders(b,9,roster))+1
                    assert first(a) == first(base)+3*x+y
                u,v = (senders(a,h,roster) for h in (16,11))
                keys.add((u,v))
                if len(v)<3 or v[2] not in (22,24) or u[:2] not in ((7,29),(33,7),(7,7),(7,33)):
                    grade = "missing"
                else:
                    grade = "right" if O["decode"](u[:2],v[2]) == (x,y) else "wrong"
                summary[grade] += 1
                readings.append((u[:2],v[:3],grade))
            print(name,date,"credit at 9",row["dates"]["9"][0], "pulse",pulse,
                  "classes",len(keys),readings)
            summary["classes"] += len(keys)
    print(summary)
    assert summary == dict(classes=25,arrivals=24,absent=12,missing=24,wrong=9,right=3)
    # Retrospective search on all twelve groups. No opening label for the decoder.
    for j,k in ((8,4),(7,4),(8,3)):
        mapping = {}
        for arms in pooled:
            for a,label in zip(arms,labels,strict=True):
                key = (senders(a,37,roster)[:j],senders(a,33,roster)[:k])
                assert tuple(map(len,key)) == (j,k)
                mapping.setdefault(key,set()).add(label)
        assert (max(map(len,mapping.values())) == 1) == ((j,k)==(8,4))
    print("Retrospective only. Eight and four senders recover the choices in all twelve groups.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
