"""Decode all first arrivals, omissions and continuing credit readings at 18."""
from collections import Counter
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))
previous = run_path(str(HERE.parent / "read.py"))
R = previous["R"]
CYCLE = (9, 7, 35)


def offset(pair):
    if None in pair:
        return None
    steps = (CYCLE.index(pair[0]) - CYCLE.index(pair[1])) % len(CYCLE)
    return -1 if steps == 2 else steps


def read():
    data = R["load"](HERE / "books.json.gz")
    first_pair = R["load"](HERE.parent / "books.json.gz")
    frozen = json.loads((HERE / "forecast.json").read_text())
    roster = {int(u): v for u, v in data["roster"].items()}
    *_, sink, _ = R["OLD"]["P"]["PRIOR"]["input_opening"]()
    programme = F["EMITTERS"] * F["TOTAL_PAIRS"]
    labels = [F["F"]["FLIGHTS"]["label"](case) for case in F["CASES"]]
    outcomes = {}
    for label in labels:
        series = data["pairs"][label]["train"]
        prior = first_pair["pairs"][label]["7/20"]
        assert prior["opening18"] == series["opening18"] and prior["shots"] == series["shots"][:2]
        credit = series["opening18"]
        pages, reads = [], []
        counts = [Counter() for _ in F["EMITTERS"]]
        for i, (home, shot) in enumerate(zip(programme, series["shots"], strict=True)):
            assert shot["grant"][::2] == [home, 1]
            path, _ = R["route"](home, shot["books"], roster, sink)
            words = previous["names"](shot["books"], 18, data["roster"])
            receipts = [u for kind, u in words if kind == "get"]
            assert receipts == [u for u, v in zip(path, path[1:]) if v == 18]
            reads.append(receipts[0] if receipts else None)
            counts[i % 2].update(receipts)
            credit += len(receipts)
            assert credit == shot["credit18"]
            pages.extend(words)
        assert pages == previous["names"]({"18": series["journal18"]}, 18, data["roster"])
        payouts = [u for kind, u in pages if kind == "pay"]
        assert all(u == CYCLE[(CYCLE.index(payouts[0])+i)%3] for i, u in enumerate(payouts))
        pairs = list(zip(reads[::2], reads[1::2], strict=True))
        assert [list(a) for a in pairs[:F["REGISTERED_PAIRS"]]] == frozen[label]
        outcomes[label] = pairs
        for j, window in enumerate((pairs[:32], pairs[32:])):
            print(label, "half", j+1, [dict(Counter(pair[i] for pair in window)) for i in range(2)])
        print(label, "signed offsets", dict(Counter(map(offset, pairs))), "all receipts", counts)
    left, right, replacement = (outcomes[label] for label in labels)
    assert left == replacement
    original, control = [data["pairs"][label]["train"] for label in (labels[0], labels[2])]
    assert original["journal18"] == control["journal18"]
    assert [s["books"] for s in original["shots"]] == [s["books"] for s in control["shots"]]
    changed = [i for i, (x,y) in enumerate(zip(left, right), 1) if x != y]
    both = Counter((offset(x),offset(y)) for x,y in zip(left,right) if None not in (*x,*y))
    assert both == {(1,-1):1, (1,1):17, (-1,-1):3}
    assert changed == [1,10,11,19,50,59,60,61,64]
    print("Changed pair indices", changed, "jointly detected offsets", dict(both))
    return outcomes


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    read()
