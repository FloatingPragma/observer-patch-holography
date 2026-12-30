"""Predict the held probe after matching five local books, one older flight and the purchase prices."""
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PROTOCOL = run_path(str(HERE.parent / "forecast.py"))
P = PROTOCOL["P"]
HOMES = PROTOCOL["HOMES"]
STATIONS = (18, 27, 44, 67, 108)
PANELS = (
    ((1,4,3), (2,2,0), (2,2,3), (3,1,2), (3,1,4), (3,5,1), (4,4,0), (5,3,1)),
    ((1,4,4), (2,3,3), (2,5,1), (3,1,0), (3,2,2), (3,2,3), (4,4,1), (5,1,0)),
)


def load(path):
    with gzip.open(path, "rt") as source:
        return json.load(source)


def calibrations():
    origin = HERE.parents[2]
    source_cases = load(origin / "books.json.gz")["cases"]
    old_probes = load(HERE.parents[1] / "books.json.gz")["flights"]
    result = {}
    for key, source in source_cases.items():
        funding = source["funding"]
        if funding.get("35", 0):
            continue
        amounts = tuple(funding.get(str(u), 0) for u in HOMES)
        assert amounts not in result
        result[amounts] = source["science"], old_probes[key]["52"]
    assert len(result)==216
    return result


def compare_panels(data):
    def histogram(panel, read):
        return Counter(read(a) for a in panel)

    def paired(read):
        return [histogram(panel,read) for panel in PANELS]

    for u in STATIONS:
        left, right = paired(lambda a: data[a][0].get(str(u),""))
        assert left==right
    for index in range(3):
        left, right = paired(lambda a: a[index])
        assert left==right
    left, right = paired(sum)
    assert left==right
    left, right = paired(lambda a: tuple(sorted(data[a][1].items())))
    assert left==right
    left, right = paired(lambda a: data[a][0].get("12",""))
    assert left!=right


def make():
    earlier = calibrations()
    compare_panels(earlier)
    stock, hands, contacts, sink, _ = P["PRIOR"]["input_opening"]()
    free_route = P["PRIOR"]["BASE"]["BASE"]["local_route"]
    assert not set(PROTOCOL["CASES"]) & set(PANELS[0]+PANELS[1])
    response = {}
    by_word = defaultdict(set)
    positives = 0
    for amounts,(books,_) in sorted(earlier.items()):
        _, opened, turns = P["settle"]((*amounts,0),stock,hands,contacts,sink)
        route = free_route(27,contacts,sink,opened,turns)
        step = next((i for i,v in enumerate(route[1:],1) if v in (*HOMES,67)),None)
        stop = route[step] if step is not None else None
        by_word[books.get("12","")].add(stop==67)
        positives += int(stop==67)
        if amounts in PANELS[0]+PANELS[1]:
            response[amounts] = dict(amounts=amounts,step=step,stop=stop,path=route)
    assert all(len(values)==1 for values in by_word.values())
    assert positives==53==sum(v=={True} for v in by_word.values())
    return dict(
        panels=[[response[a] for a in panel] for panel in PANELS],
        donor12=dict(distinct_words=len(by_word), positive_words=sum(v=={True} for v in by_word.values())),
    )


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--freeze"]):
        raise SystemExit("Enable assertions. --freeze registers the forecast once.")
    forecast = make()
    raw = json.dumps(forecast,sort_keys=True,separators=(",",":"))+"\n"
    destination = HERE/"forecast.json"
    if sys.argv[1:]:
        with destination.open("x") as target:
            target.write(raw)
    assert destination.read_text()==raw
    for panel in forecast["panels"]:
        print("successes",sum(r["stop"]==67 for r in panel),"of",len(panel))
    print("Observer 12 calibration",forecast["donor12"])
