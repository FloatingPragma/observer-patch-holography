"""Audit calibration, blind predictions and limitations against the withheld books."""

from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from itertools import groupby
import json
import sys

HERE = Path(__file__).resolve().parent
if __package__:
    from .predict import Comparison, Panel, calibrate, load, predict, store
    from .replies import reconcile
else:
    sys.path.insert(0, str(HERE))
    from predict import Comparison, Panel, calibrate, load, predict, store
    from replies import reconcile

CATEGORIES = ("books", "held-books", *[f"extra-{v}" for v in range(3484, 3488)])
ORDER_PAIR = ([53, 1, 642], [57, 1, 645])


def digest(tapes):
    return sha256(
        json.dumps(tapes, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def archived(data, admitted):
    previous = set()
    spans = {}
    involved = set()
    for name in CATEGORIES:
        packet = load(f"../release_window/{name}.json.gz")
        for i, row in packet["opening"].items():
            assert row["sent"] == data["sent"][i]
            assert all(row[k] == data["early"][i][k] for k in ("near", "priority"))
        for case in packet["cases"]:
            previous.add(digest(case["words"]))
            if case.get("missed") or case["gate"] == "dark":
                continue
            panel = Panel(data["early"], case["words"], data["sent"])
            involved.update(
                (x.station, y.station) for x, y in panel.matches.values() if x.immediate
            )
            dates = Comparison(panel, admitted)
            returns = [panel.receipts[51, 2, n].mark for n in (582, 583, 584)]
            assert returns == [(72, 4), (72, 7), (72, 10)]
            assert panel.counts[0] == 3

            def span(a, b):
                diff = dates.interval(a, b)
                return [diff.low, diff.high]

            assert [span((0, n), (0, n + 1)) for n in (1, 2)] == [[2, 2], [20, 20]]
            tag = f"{case['referenceRelease'][0]}-{case['gate']}"
            assert tag not in spans
            spans[tag] = [span(returns[j], returns[j + 1]) for j in (0, 1)]
    assert involved <= admitted and len(spans) == 36
    return previous, spans


def reference(data, trial, h):
    # Independent receiver-side parsing only after the call has been saved.
    position = {}
    count = Counter()
    n = 0
    for income, words in groupby(
        bytes.fromhex(trial["words"][h]), lambda b: b % 8 >= 3
    ):
        if not income:
            continue
        n += 1
        for word in words:
            payer = data["early"][h]["priority"][word % 8 - 3]
            door = data["early"][str(payer)]["near"].index(int(h))
            count[payer] += 1
            ordinal = data["sent"][str(payer)][door] + count[payer]
            position[payer, door, ordinal] = n
    return position


def extend(data, trial, h, admitted):
    # This additional boundary comparison was chosen AFTER the second
    # series. The other measurements never use the gate or release date.
    h = int(h)
    public = {i: w for i, w in trial["words"].items() if int(i) != h}
    panel = Panel(data["early"], public, data["sent"])
    clock = Comparison(panel, admitted)
    loose = reconcile(h, data["early"], data["sent"], panel, clock, admitted)
    if h != 34 or all(len(s) == 1 for s in loose.values()):
        return loose, loose
    first = panel.receipts[49, 1, 605].mark
    assert first == (74, 1)
    for mark in clock.time:
        clock.impose(clock.bounded, first, mark, 0)
    return loose, reconcile(h, data["early"], data["sent"], panel, clock, admitted)


def score(data, calls, prior, admitted):
    seen = set()
    totals = defaultdict(Counter)
    changes = defaultdict(lambda: defaultdict(set))
    missed = []
    ambiguous = []
    for i, (trial, menu) in enumerate(zip(data["trials"], calls, strict=True)):
        if menu is None:
            missed.append(trial["control"])
            assert trial["extra"] is None and trial["reference"] is not None
            continue
        donor = trial["control"][1]
        tapes = trial["words"]
        code = digest(tapes)
        kind = "repeat" if code in prior else "new"
        scopes = [kind]
        if code not in seen:
            scopes.append("distinct " + kind)
        seen.add(code)
        for group in scopes:
            totals[group]["runs"] += 1
        complete = Panel(data["early"], tapes, data["sent"])
        assert len(complete.receipts) == len(complete.matches)
        for h, results in menu.items():
            assert int(h) not in (49, 72, donor)
            loose, tight = extend(data, trial, h, admitted)
            assert len(loose) == len(results)
            truth = reference(data, trial, h)
            for x, y, forecast, order, *saved in results:
                a, b = tuple(x), tuple(y)
                u, v = truth[a], truth[b]
                assert (u, v) == (
                    complete.receipts[a].intake,
                    complete.receipts[b].intake,
                )
                fact = (v > u) - (v < u)
                pair = a, b
                if saved:
                    assert saved == [sorted(loose[pair])]
                assert forecast in (None, fact) and order in (None, fact)
                assert fact in tight[pair] <= loose[pair]
                if forecast is not None:
                    assert loose[pair] == {forecast}
                if len(tight[pair]) != 1:
                    assert h == "34" and (x, y) == ORDER_PAIR and tight[pair] == {-1, 1}
                    ambiguous.append(i)
                for group in scopes:
                    c = totals[group]
                    c["pairs"] += 1
                    c["issueOrder"] += order is not None
                    c["direct"] += forecast is not None
                    c["exits"] += len(loose[pair]) == 1
                    c["cut"] += len(tight[pair]) == 1
                    c["commonIntake"] += fact == 0
                    if len(loose[pair]) == 1:
                        changes[group][h, a, b].add(fact)
    for group, counts in totals.items():
        counts["bothOrders"] = sum({1, -1} <= v for v in changes[group].values())
    return dict(counts=dict(totals), missed=missed, ambiguous=ambiguous), seen


def report():
    data = load("trials.json.gz")
    admitted, cal = calibrate(data["early"])
    old, spans = archived(data, admitted)
    first = load("forecast.json")
    assert predict(data) == first
    discovery, recorded = score(data, first["calls"], old, admitted)
    data["trials"] = load("followup.json.gz")
    held = load("followup-forecast.json")
    assert predict(data, True) == held
    followup, _ = score(data, held["calls"], old | recorded, admitted)
    return dict(calibration=cal, original=spans, first=discovery, followup=followup)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the replay.")
    results = report()
    for stage in ("first", "followup"):
        print(stage, results[stage]["counts"])
    store("readings.json", results)
