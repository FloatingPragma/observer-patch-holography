"""Verify the held outcome, the two marginals and the finite entropy identity."""
from collections import Counter
from fractions import Fraction
from math import isclose, log
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))
R = run_path(str(HERE.parent / "read.py"))
B = run_path(str(HERE.parents[3] / "turnaround/interval_clocks/carried_source/read.py"))
route = R["BASE"]["P"]["FREE_READ"]["recorded_route"]
load = R["load"]
WORDS, HOMES = F["WORDS"], F["HOMES"]


def entropy(probabilities):
    return -sum(p * log(p) for p in probabilities if p)


def read():
    archive = load(HERE / "books.json.gz")
    targets = json.loads((HERE / "forecast.json").read_text())
    base = load(HERE.parents[1] / "books.json.gz")
    old = load(HERE.parent / "books.json.gz")["flights"]
    _, _, roster, sink, _ = F["P"]["PRIOR"]["input_opening"]()
    B["R"]["register"](roster, archive["roster"])
    by_load = {tuple(s["funding"].get(str(u), 0) for u in HOMES): (key, s)
               for key, s in base["cases"].items() if "35" not in s["funding"]}
    price = B["P"]["D"]["PRICE"]
    source, _, _, _, first, _ = price["P"]["inputs"]()
    panel = source["panels"]["97"]
    beginning = (panel["source"], panel["trials"][price["F"]["WEAK"]]["books"],
                 first["books"]["97"]["flights"]["0"])
    outcomes, journeys, launches, detector = [], [], [], []
    for amounts, test, target in zip(F["CASES"], archive["trials"], targets, strict=True):
        key, prepared = by_load[amounts]
        local = test["science"]
        assert test["funding"] == prepared["funding"] and local == prepared["science"]
        x, y = (word.index(local[str(u)]) for u, word in WORDS.items())
        launches.append(local["27"])
        detector.append(local.get("67", ""))
        assert all(not set(tape) & set(map(str, HOMES)) for tape in old[key].values())
        journeys.append(json.dumps(old[key], sort_keys=True))
        pages = (*beginning, local)
        assert test["purchase"] == [27, len(B["local"](pages, 27)), 1]
        full, _ = route(27, test["full"], roster, sink)
        prefix, _ = route(27, test["prefix"], roster, sink)
        step = len(prefix) - 1
        assert target["amounts"] == list(amounts) and full == target["path"]
        assert prefix == full[:step + 1] and step == target["step"]
        stop = prefix[-1]
        assert stop == test["stop"] == target["stop"]
        assert stop in (*HOMES, 67) and not set(prefix[1:-1]) & {*HOMES, 67}
        assert route(stop, test["next_issue"], roster, sink)[0] == full[step:step + 2]
        for u in test["prefix"].keys() | test["next_issue"].keys():
            at_cut = test["prefix"].get(u, "") + test["next_issue"].get(u, "")
            assert test["full"][u].startswith(at_cut)
        success = int(stop == 67)
        assert success == x * y
        if success:
            assert prefix == [27, 44, 67] and full[step + 1] == 42
        meter_word = B["local"]((*pages, test["prefix"]), 67)
        credit = sum(op >= 3 for op in meter_word)
        B["check_assay"](test["assay"], 67, credit, len(meter_word) - credit,
                         [1 - success, 1, 1], roster, sink)
        outcomes.append((x, y))
    assert outcomes == [(0, 0), (1, 1), (1, 0), (1, 0), (1, 0), (0, 1)]
    assert len(set(journeys)) == 2 and Counter(journeys[:3]) == Counter(journeys[3:])
    assert len(set(launches)) == 6 and Counter(detector[:3]) != Counter(detector[3:])
    for i in range(3):
        assert sorted(a[i] for a in F["CASES"][:3]) == sorted(a[i] for a in F["CASES"][3:]) == [1, 2, 4]
    for i in (0, 1):
        assert Counter(o[i] for o in outcomes[:3]) == Counter(o[i] for o in outcomes[3:])
    even, odd = Counter(outcomes[:3]), Counter(outcomes[3:])

    def joint(t):
        return [(t * even[s] + (1 - t) * odd[s]) / 3 for s in ((0, 0), (0, 1), (1, 0), (1, 1))]

    t = Fraction(2, 3)
    assert joint(t) == [Fraction(2, 9), Fraction(1, 9), Fraction(4, 9), Fraction(2, 9)]
    assert isclose(entropy(joint(1)) - entropy(joint(0)), 2 * log(2) / 3)
    assert isclose(entropy(joint(t)) - entropy(joint(1)), log(3) - 4 * log(2) / 3)
    assert entropy(joint(3 * 0.09134)) < log(3) < entropy(joint(3 * 0.09136))
    print("Observer 67 spends the arrival on a job in 1/3 cyclic and 0/3 anticyclic trials.")
    print("Joint entropy increases by (2/3) ln 2 from anticyclic to cyclic. The independent mixture has higher entropy still.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    read()
