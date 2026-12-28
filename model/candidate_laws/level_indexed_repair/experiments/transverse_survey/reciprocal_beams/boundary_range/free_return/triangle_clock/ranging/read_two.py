"""Compare separate and joint returning contrasts on one caller's marked journal."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE / "read.py"))
SENSORS = (26, 30)
END, RELEASE = 24, 9


def measure(sites, arms):
    reports = {}
    for mode, arm in arms.items():
        words = lab["book"](arm["words"])
        lab["incidence"](sites, words)
        reports[mode] = {
            h: lab["observer"](sites, words, h, clock, budget=END)
            for h, clock in ((47, 70), (13, 24), (51, 72))
        }
    first = {
        h: lab["diff"](reports["quiet"][h][0], reports["0"][h][0]) for h in (13, 51)
    }
    variants = {}
    patterns = {}
    anchors = {}
    for k in range(4):
        active = str(k)
        cuts = arms[active]["grantsAtVersion"]
        actual = []
        for i, h in enumerate((13, 51)):
            bins, marks = reports[active][h]
            assert bins[:RELEASE] == reports["0"][h][0][:RELEASE]
            granted = (k >> i) & 1 and first[h] is not None and first[h] <= RELEASE
            assert (str(h) in cuts) == bool(granted)
            if granted:
                version = cuts[str(h)]
                assert marks[RELEASE - 1][0] <= version < marks[RELEASE][0]
                actual.append(h)
        bins, marks = reports[active][47]
        assert marks[0][0] <= cuts["47"] < marks[1][0]
        assert bins[:RELEASE] == reports["0"][47][0][:RELEASE]
        totals = [0, 0]
        counts = []
        for b in bins:
            for i, v in enumerate(SENSORS):
                totals[i] += b.count(v)
            counts.append(tuple(totals))
        variants[k] = counts
        patterns[k] = tuple(bins[RELEASE:])
        anchors[k] = actual

    def excess(k, i):
        return [a - b for a, b in zip(variants[k][i], variants[0][i], strict=True)]

    extra = {}
    for k in range(1, 4):
        assert all(
            x <= y <= z
            for i in range(END)
            for x, y, z in zip(
                variants[0][i], variants[k][i], variants[3][i], strict=True
            )
        )
        start = next((i for i in range(END) if any(excess(k, i))), None)
        extra[str(k)] = dict(
            firstAtMark=None if start is None else start + 1,
            firstExtra=None if start is None else excess(k, start),
            lastExtra=excess(k, -1),
            replied=anchors[k],
        )
    # In a blinded quartet, monotonicity puts "neither" below both singles
    # and "both" above them at every contact and mark. Summing prefixes
    # preserves strict separation as soon as it occurs on any contact.
    sums = [0] * 4
    resolved = None
    for i in range(RELEASE, END):
        sums = [sums[k] + sum(variants[k][i]) for k in range(4)]
        order = sorted(range(4), key=sums.__getitem__)
        if sums[order[0]] < sums[order[1]] and sums[order[2]] < sums[order[3]]:
            assert (order[0], order[3]) == (0, 3)
            if resolved is None:
                resolved = i + 1
    final = [sum(variants[k][-1]) for k in range(4)]
    terminal = final[0] < min(final[1:3]) and max(final[1:3]) < final[3]
    residual = [
        [
            d - b - c + a
            for a, b, c, d in zip(*(variants[k][i] for k in range(4)), strict=True)
        ]
        for i in range(END)
    ]
    bad = next((i for i in range(END) if any(residual[i])), None)
    row = dict(
        alarms=first,
        blindedBothAndNeitherAt=resolved,
        finalCountAloneSeparates=terminal,
        endpointScoreMargin=min(min(sums[1:3]) - sums[0], sums[3] - max(sums[1:3])),
        responses=extra,
        additiveThroughEnd=bad is None,
        firstNonlinearAt=None if bad is None else bad + 1,
        finalMixedDifference=residual[-1],
        rangeOfMixedCounts=[
            min(min(v) for v in residual),
            max(max(v) for v in residual),
        ],
    )
    return row, patterns


def run(held):
    files = ["two-targets.json.gz"] + (["held-two-targets.json.gz"] if held else [])
    data = {}
    for file in files:
        data.update(lab["load"](HERE / file))
    by_case = {}
    summary = {}
    trained = None
    for s in sorted({int(key.split("/")[0]) for key in data}):
        labels = defaultdict(Counter)
        hit = Counter()
        arms = Counter()
        for m in range(16):
            key = f"{s}/{m}"
            row, patterns = measure(lab["site_books"](s, m), data[key])
            by_case[key] = row
            for k, w in patterns.items():
                labels[w][k] += 1
                if trained is not None:
                    predicted = trained.get(w, {})
                    if not predicted:
                        hit["unseen"] += 1
                    elif len(predicted) > 1:
                        hit["ambiguous"] += 1
                    else:
                        hit["correct" if k in predicted else "wrong"] += 1
            for k, h in ((1, 13), (2, 51)):
                z = row["responses"][str(k)]
                name = str(h) + "/"
                if not z["replied"]:
                    arms[name + "untriggered"] += 1
                if z["firstExtra"] is None:
                    verdict = "silent"
                elif z["firstExtra"] == ([1, 0] if k == 1 else [0, 1]):
                    verdict = "own"
                elif sum(a > 0 for a in z["firstExtra"]) == 2:
                    verdict = "both"
                else:
                    verdict = "other"
                arms[name + verdict] += 1
        if trained is None:
            trained = dict(labels)
        cohort = [by_case[f"{s}/{m}"] for m in range(16)]
        summary[str(s)] = dict(
            firstExcessContact=dict(arms),
            blindQuartetDates=dict(
                Counter(str(v["blindedBothAndNeitherAt"]) for v in cohort)
            ),
            terminalCountSeparates=sum(v["finalCountAloneSeparates"] for v in cohort),
            locallyOptimalCorrectOutOf64=sum(max(c.values()) for c in labels.values()),
            originalDictionary=dict(hit),
            wholeWordLabels=len(labels),
            additiveOnAllPrefixes=sum(row["additiveThroughEnd"] for row in cohort),
            jointChangesEvenAtLastMark=sum(
                any(row["finalMixedDifference"]) for row in cohort
            ),
        )
    return dict(summary=summary, cases=by_case)


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--held", action="store_true")
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Assertions required")
    raw = json.dumps(run(args.held), indent=2) + "\n"
    out = HERE / ("held-two-readings.json" if args.held else "two-readings.json")
    if args.record:
        out.write_text(raw)
    assert out.read_text() == raw
    print(
        "First doors, two target decisions, superposition and held journal decoding replayed."
    )
