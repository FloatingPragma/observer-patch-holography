"""Read the remote measurement, the coarse report and every native intervention."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "read.py"))
tickets, inventory, signed, received, assay, blind = (
    LAB[k] for k in ("tickets", "inventory", "signed", "received", "target_assay", "blind_resident")
)
PRIOR = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
KNOWN = json.loads((HERE.parent / "readings.json").read_text())["cases"]
CALIBRATED = {v["arms"]["burst3/1"]["signalCreditAt5"]: v["before"]["ternary"]
              for v in KNOWN.values() if "burst3/1" in v["arms"]}


def join(*blocks):
    stations = set().union(*(b.keys() for b in blocks))
    return {u: "".join(b.get(u, "") for b in blocks) for u in stations}


def stage(data, start_credit, initial, doors, priority, q, offset):
    active = 0
    sources = []
    for slot in data["slots"]:
        edges, _ = tickets(slot, doors, priority)
        target = received(slot, 8, priority)
        assert target in ([], [25])
        active += len(target)
        all_edges = Counter()
        if target:
            all_edges.update((25,v,0) for v in doors[25])
            out = [v for v in doors[8] if edges[8,v,0]]
            assert len(out) == 1
            all_edges[8,out[0],0] += 1
        delivery = received(slot, 5, priority)
        assert delivery in ([8], [16])
        if delivery == [16]:
            all_edges.update((16,v,0) for v in doors[16])
        assert edges == all_edges
        sources.extend(delivery)
    assert len(sources) == 3
    marker, _ = tickets(data["mark"], doors, priority)
    assert marker == Counter((0,v,0) for v in doors[0])
    assert data["complete"] == join(*data["slots"], data["mark"], data["science"])
    # The receiver opens the window on a paid marker from 0. It need not
    # consult the target, know how many of the three true credits came from it,
    # or use the scheduler to choose the crop.
    tape = received(data["complete"], 5, priority)
    mark = tape.index(0)
    assert mark == 3 and len(tape) == 18
    own = bytes.fromhex(data["complete"]["5"])
    assert all(b >= 3 for b in own)
    window = own[mark+1:].hex()
    inferred = blind(window, priority[5], CALIBRATED)
    predicted = signed(initial+active)
    assert inferred == predicted
    mid, at_send, final = (assay(data[k], doors, priority, q, offset)
                           for k in ("afterTurns", "emission", "after"))
    assert mid == final and final["holding"] == 1
    assert at_send["ternary"] == mid["ternary"] == inferred
    assert at_send["readyPayee"] == 5
    beam, turns = tickets(data["science"], doors, priority)
    assert beam[25,8,0] == 3 and beam[8,5,0] == 1
    assert sorted(turns[8]) == [0,1,2]
    target_clock = received(data["science"],8,priority)
    assert target_clock == [25]*3
    return {"activeTurns":active, "interventionPayersAt5":sources,
            "markedCreditAt5":start_credit+4, "signalCreditAt5":start_credit+5+tape[4:].index(8),
            "closingCreditAt5":start_credit+18, "sign":inferred, "holdingAt8":final["holding"],
            "readyPayeeAt8":final["readyPayee"]}


def evaluate(data, prior):
    doors, priority = data["doors"], data["priority"]
    assert doors == prior["doors"] and priority == prior["priority"]
    _, q, offset = inventory(doors)
    results = {}
    coarse_views = {}
    filter_views = {k:{} for k in range(3)}
    for n, case in data["cases"].items():
        old = prior["cases"][n]
        assert case["opening"] == old["opening"]
        assert case["first"] == old["trials"]["burst3/1"]["science"]
        assert case["firstEmission"] == old["trials"]["burst3/1"]["emission"]
        tickets(case["first"], doors, priority)
        initial = blind(case["first"]["5"], priority[5], CALIBRATED)
        coarse, _ = tickets(case["coarse"], doors, priority)
        assert coarse == Counter([(5,0,0), *((11,v,0) for v in doors[11])])
        received_by_0 = received(case["coarse"], 0, priority)
        assert received_by_0 == ([5,11] if initial else [11,5])
        coarse_views[initial] = join(case["opening"],case["first"],case["coarse"])["0"]
        settled = assay(case["afterReport"], doors, priority, q, offset)
        assert settled == KNOWN[n]["before"] and settled["ternary"] == initial
        accepted = received_by_0 == [5,11]
        programs = {"none":[0], "one":[1], "two":[2], "three":[3], "one-then-two":[1,2],
                    "three-then-none":[3,0], "feedback":[int(accepted)]}
        readings = {}
        for label, trial in case["trials"].items():
            last = initial
            credit = 14
            runs = []
            complete = [case["first"],case["coarse"]]
            for block in trial["stages"]:
                rec = stage(block, credit, last, doors, priority, q, offset)
                runs.append(rec)
                last, credit = rec["sign"], rec["closingCreditAt5"]
                complete.append(block["complete"])
            assert [r["activeTurns"] for r in runs] == programs[label]
            assert trial["whole"] == join(*complete)
            assert len(received(trial["whole"],5,priority)) == credit
            readings[label] = runs
        assert readings["one-then-two"][0]["sign"] != readings["three-then-none"][0]["sign"]
        assert readings["one-then-two"][-1]["sign"] == initial == readings["three-then-none"][-1]["sign"]
        filters = {}
        for setting, trial in case["filters"].items():
            k = int(setting)
            forward = stage(trial["forward"], 14, initial, doors, priority, q, offset)
            assert forward["activeTurns"] == k
            mid = forward["sign"]
            order = received(trial["coarse"], 0, priority)
            asserted = order == [5,11]
            assert order == ([5,11] if mid else [11,5])
            edges, _ = tickets(trial["coarse"], doors, priority)
            assert edges == coarse
            backward = stage(trial["backward"], 32, mid, doors, priority, q, offset)
            assert backward["activeTurns"] == (-k)%3
            assert backward["sign"] == initial and backward["holdingAt8"] == 1
            assert backward["readyPayeeAt8"] == KNOWN[n]["before"]["readyPayee"]
            all_but_open = join(case["first"], trial["forward"]["complete"], trial["coarse"],
                                trial["backward"]["complete"])
            assert all_but_open == trial["whole"]
            filter_views[k][initial] = join(case["opening"], trial["whole"])["0"]
            filters[setting] = {"accepted":asserted,"orderAt0":order,"atReportSign":mid,
                                "finalSign":backward["sign"], "finalSignalCreditAt5":backward["signalCreditAt5"]}
        results[str(initial)] = {"firstSign":initial,"coarsePayersAt0":received_by_0,
                                 "afterReport":settled, "programs":readings, "filters":filters}
    assert coarse_views[-1] == coarse_views[1] != coarse_views[0]
    subsets = {frozenset(), frozenset((-1,0,1))}
    for k, views in filter_views.items():
        yes = {s for s in views if results[str(s)]["filters"][str(k)]["accepted"]}
        no = set(views)-yes
        assert no == {signed(-k)} and len({views[s] for s in yes}) == 1
        assert all(views[n] != views[y] for n in no for y in yes)
        subsets.update((frozenset(yes), frozenset(no)))
    assert len(subsets) == 8 and set(results) == {"-1","0","1"}
    return results


def check():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    a = evaluate(data["ordinary"], PRIOR["ordinary"])
    assert a == evaluate(data["reversed"], PRIOR["reversed"])
    return {"initialReadings":a,"priorities":2,"programBranches":42,"continuingStageReadings":54,
            "calibratedSignAtWithinWindowCredit":CALIBRATED, "transformedFilterBranches":18,
            "additionalFilterReadings":36}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    s = json.dumps(check(),indent=2,sort_keys=True)+"\n"
    dst = HERE / "readings.json"
    if sys.argv[1:] == ["--record"]:
        dst.write_text(s)
    assert s == dst.read_text()
    print("42 branches, 54 continuing measurements. All three signs obey the predicted rotations.")
    print("18 additional rotated-filter branches cover all six nonconstant predicates and restore both accepted alternatives.")
