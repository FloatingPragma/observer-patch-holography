"""Audit local predictions against separately matched journals, without the engine."""

import argparse
from collections import Counter, defaultdict
from functools import cache
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
import predict as local  # noqa: E402
from read_beams import CUT, book, incidence, load  # noqa: E402
import relay_times  # noqa: E402
import unmounted  # noqa: E402
import before  # noqa: E402


@cache
def wiring():
    # Admit only the measured ordering of the contacts. Ordinals start afresh.
    sites = load(CUT / "nested_sources/books-202-1501.json.gz")["sites"]
    ports = {
        int(h): dict(near=row["near"], priority=row["priority"],
                     debit=0, credit=0, sent=[0, 0, 0])
        for h, row in sites.items()
    }
    for h, targets in local.DOORS.items():
        assert tuple(ports[h]["near"]) == targets
    for h, (side, slot, depth) in local.MOUNTS.items():
        assert ports[h]["near"][side] == ports[h]["priority"][slot - 3]
        assert ports[h]["near"][side] == local.BRANCH[4 - depth]
    return ports


def match(words, interior, controls, turns=288):
    """Match every paid transfer. Count the interventions at the books of issue."""
    state = wiring()
    records, _, _, sent, got, *_ = incidence(state, words)
    assert sent.keys() == got.keys()
    issues = Counter()
    for h, raw in words.items():
        ops = [w & 7 for w in raw]
        assert all(w < 6 for w in ops)
        doors = [w for w in ops if w < 3]
        assert all(b == (a + 1) % 3 for a, b in zip(doors, doors[1:]))
        if h in interior:
            assert all((op >= 3) == (i % 2 == 0) for i, op in enumerate(ops))
            assert len(ops) == 2 * len(doors)
        elif doors:
            issues[h] = len(doors)
    assert issues == Counter({6: 3 * turns, 9: 3 * turns, **controls})
    return records, sent, got


def score_paths(words, depth, prediction):
    inside = local.BRANCH[:depth]
    records, sent, got = match(words, {1, 2, *inside}, {})
    tickets = [t for t in sent if t[:2] == (1, 1)]
    windows = list(local.decisions(words[1], 1, 4))
    assert len(windows) >= local.LAST
    credits = defaultdict(list)
    incoming = defaultdict(list)
    parents = dict(zip(inside, (1, *inside)))
    for n, wanted in enumerate(prediction, local.FIRST):
        ticket = tickets[n - 1]
        path = [1]
        while True:
            i = got[ticket]
            h, _, credit, *_ = records[i]
            path.append(h)
            if h != 1:
                credits[h].append(credit)
                if ticket[0] == parents.get(h):
                    incoming[h].append((n, credit))
            if h not in inside:
                break
            ticket = records[i + 1][4]
            assert sent[ticket] == i + 1
        assert tuple(path) == wanted
        assert windows[n - 1][1] == (wanted[-1] == 1)
    # The forecast implies the receiving credit relative to the first
    # matched arrival at that home for every later hit, including turnbacks.
    expected = Counter(h for path in prediction for h in path[1:] if h != 1)
    assert credits.keys() == expected.keys()
    for h, dates in credits.items():
        assert [x - dates[0] for x in dates] == list(range(expected[h]))
    # Time just the arrivals from the parent using *all* credits. The
    # prediction has to place the extra receipts from the far side too.
    gaps = Counter()
    for home in inside:
        clock, predicted = 0, []
        for n, path in enumerate(prediction, local.FIRST):
            for source, target in zip(path, path[1:]):
                if target == home:
                    clock += 1
                    if source == parents[home]:
                        predicted.append((n, clock))

        def spans(series):
            return [(a, b, y - x) for (a, x), (b, y) in zip(series, series[1:])]

        assert spans(incoming[home]) == spans(predicted)
        gaps.update(delta for _, _, delta in spans(predicted))
    return expected, gaps


def survey(rows):
    expected = {(seed, mask, d, mode) for seed, mask, d, mode in product(
        range(1505, 1509), (0, 15), (2, 3, 4), ("alternate", "block", "extra")
    ) if mode != "extra" or d == 3}
    forecasts, errors = {}, []
    counts, dates, gaps = Counter(), Counter(), Counter()
    for name, row in rows.items():
        # This reader stops when the 75th answer arrives. No settings supplied.
        depth, phase, prediction = local.forecast(iter(bytes.fromhex(row["1"])))
        seed, mask, truth, mode = name.split("/")
        expected.remove((int(seed), int(mask), int(truth), mode))
        assert depth == int(truth)
        words = book(row)
        if mode == "extra":
            match(words, {1, 2, *local.BRANCH[:depth]}, {13: 3})
            observed = [b for _, b in local.decisions(words[1], 1, 4)]
            errors.append(sum((path[-1] == 1) != answer for path, answer in zip(
                prediction, observed[local.FIRST - 1:local.LAST], strict=True)))
            continue
        key = (seed, mask, truth)
        saved = forecasts.setdefault(key, phase)
        assert saved == phase
        hits, intervals = score_paths(words, depth, prediction)
        counts["arms"] += 1
        counts["paths"] += len(prediction)
        gaps.update(intervals)
        dates.update(hits)
    assert not expected and all(errors)
    return dict(counts, receipts=dict(dates), parentGaps=dict(gaps),
                wrongWithExtra=sorted(errors),
                phases={str(d): sorted({v for k, v in forecasts.items() if int(k[2]) == d})
                        for d in (2, 3, 4)})


def signals(rows):
    # Independent reading of the registered doses, in the order of the plan.
    doses = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (2, 1, 1), (2, 1, 1)]
    doses += [(0, 0, n) for n in (3, 8, 21, 55, 1155, 9240)]
    expected = {f"{s}/{m}/{k}" for s, m, k in product(
        (1509, 1510), ("alternate", "block"), range(len(doses))
    ) if k < 11 or (s, m) == (1509, "alternate")}
    assert rows.keys() == expected
    reports = {}
    for name, row in rows.items():
        words = book(row.get("words", row))
        readings = [local.shift(h, words[h]) for h in local.MOUNTS]
        # Only the scorer sees the cuts and checks the admission counts.
        k = int(name.split("/")[-1])
        x, y, z = doses[k]
        amount = 8 * x + 3 * y + z
        controls = {h: 3 * n for h, n in zip((28, 51, 70), (x, y, z)) if n}
        match(words, {1, 2, *local.BRANCH}, controls)
        if controls:
            for h, (_, early, late) in zip(local.MOUNTS, readings):
                a, b = row["cuts"][str(h)]
                assert early < a <= b <= late
        shifts = [s for s, _, _ in readings]
        assert shifts == [amount % 55, amount % 21, amount % 8, z % 3]
        merged = sum(a * (9240 // q) * pow(9240 // q, -1, q)
                     for a, q in zip(shifts, (55, 21, 8))) % 9240
        assert merged == amount % 9240
        saved = reports.setdefault(k, shifts)
        assert saved == shifts
    # A payment into 30 and three into 47 tie. Where can a reader tell?
    for seed, mode in product((1509, 1510), ("alternate", "block")):
        a, b = (book(rows[f"{seed}/{mode}/{k}"]["words"]) for k in (2, 6))
        for h in (1, 4, 15):
            assert [v & 7 for v in a[h]] == [v & 7 for v in b[h]]
        # 51 is the only other source of receipts at 30 besides 15 and 47.
        assert wiring()[30]["priority"][0] == 51
        assert [sum((v & 7) == 3 for v in w[30]) for w in (a, b)] == [1, 0]
    return dict(trials=len(rows), shifts=[reports[k] for k in range(len(doses))])


def report():
    data = load(HERE / "clock-books.json.gz")
    original = load(HERE.parent / "dual-books.json.gz")

    def unpack(raw):
        return match(book(raw), relay_times.INSIDE, {}, turns=144)

    return dict(
        forecast=survey(data["forecast"]),
        sources=signals(data["shifts"]),
        whole=unmounted.audit(load(HERE / "whole-books.json.gz")),
        prior=before.audit(load(HERE / "prior-books.json.gz")),
        timing=relay_times.check(original, data["transfer"], unpack),
    )


def card(label, substrate, observer, clock, reading, *values):
    return dict(label=label, substrate=substrate, observer=observer, clock=clock,
                reading=reading, values=[dict(label=k, value=str(v)) for k, v in values])


def replay(data):
    f = data["forecast"]
    control = f["wrongWithExtra"]
    source = data["sources"]
    tm = data["timing"]
    transfer = data["whole"]["transfer"]
    prior = list(data["prior"].values())
    return dict(
        id="return-clocks",
        title="Can one observer predict another clock from returns?",
        rows=["OW-27"],
        preparation="Level Indexed Repair v0.1. Serial pulses on bounded Level 202 "
                    "and ordinary releases on whole Levels 0 to 4 and a bounded Level 202 patch.",
        scope="Measured receipt intervals on supplied branches. Physical proper time, "
              "geometry and a gravitational source remain open. The final law remains open.",
        frames=[
            card("Listen at 1", "Alternate or group the turns of emitters 6 and 9.",
                 "1", "First 75 closed questions to 4",
                 "After an issue towards 4, does 4 pay 1 next? The answer sequence "
                 "identifies a branch length in this family and its local phase.",
                 ("Uninterrupted preparations", f["arms"]),
                 ("Later paths predicted", f["paths"])),
            card("Ask the receiving clocks", "Match each transfer at its two ends.",
                 "4, 15, 30 and 47 where active", "All local receipts count.",
                 "On opening 1505 with three relays and placement 0, arrivals 82 and "
                 "83 from 1 are two credits apart at 4. A payment from 15 intervenes.",
                 ("One-credit gaps", f["parentGaps"][1]), ("Two-credit gaps", f["parentGaps"][2])),
            card("Introduce a new input", "Give 13 a full turn between halves.",
                 "1", "Questions 77 to 156",
                 "Every control breaks the original forecast. One additional payment "
                 "into the branch changes the phase.",
                 ("Controls", len(control)), ("Wrong per control", f"{min(control)} to {max(control)}")),
            card("Compare four local phases", "Introduce work between two quiet windows.",
                 "1, 4, 15 and 30", "Count the issues separating the windows.",
                 "One input at 30 and three at 47 give the same four shifts. "
                 "Only the first case includes a payment from 51 to 30.",
                 ("Trials", source["trials"]), ("Tied shifts", "3, 3, 3, 0")),
            card("Remove the mounted service", "Use ordinary releases at Levels 0 through 4.",
                 "0 and a middle witness", "48 calibration clearances, then 24 joint releases",
                 "Exterior issues in each new clearance determine hidden credit increments. "
                 "The same clearance can include feedback.",
                 ("Determined with 0 alone on transfer", transfer["first"]["clocks"]),
                 ("With middle witness", transfer["both"]["clocks"])),
            card("Predict before release", "Collect the last exterior issues on six fresh runs.",
                 "Exterior readers", "Before any joint grant",
                 "Use only earlier reports, known wiring and planned releases. "
                 "A wrong last issue at 0 spoils the forecast on every opening.",
                 ("Determined increments", sum(r["increments"] for r in prior)),
                 ("Panel on Level 4", data["prior"]["4"]["witnesses"]),
                 ("Releases missed with wrong report", sum(r["controlErrors"] for r in prior))),
            card("Try a finer clock", "Revisit the alternating three-relay surveys.",
                 "16 participating homes", "Independent clock origins and one-credit windows",
                 "A rule using two earlier payers admits a common transfer time. "
                 "The source guess from a fixed-delay test fails on new openings.",
                 ("Additional compatible histories", tm["compatible"]["additional"]),
                 ("Wrong source guesses", tm["sourceTest"]["additional"]["wrong"])),
        ],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    data = report()
    for name, value in (("readings", data), ("replay", replay(data))):
        text = json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True) + "\n"
        path = HERE / f"{name}.json"
        if args.record:
            path.write_text(text, encoding="utf-8", newline="\n")
        assert text == path.read_text(encoding="utf-8")
    print("Return predictions, source comparisons and clock witnesses reproduced.")
