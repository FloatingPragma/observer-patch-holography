"""Compare each actual directional word with the frozen all-origin dictionary."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from predict import DONORS, N, forecast, packed, read  # noqa: E402

calibrate_panel = runpy.run_path(str(HERE.parents[1] / "check.py"))["calibration"]


def directions(word):
    return bytes(x & 7 for x in bytes.fromhex(word)).hex()


def ambiguity(menu, depth):
    classes = defaultdict(list)
    for donor in range(N):
        classes[tuple(menu[donor][: depth + 1])].append(donor)
    return classes


def summary(classes, panel, blank):
    totals = Counter()
    totals["blankTrials"] = 1
    totals["blankUniquelyIdentified"] = int(blank not in classes)
    sizes = Counter()
    for word, sources in classes.items():
        values = Counter(panel[u] for u in sources)
        count = len(sources)
        totals["trials"] += count
        totals["uniqueOrigin"] += int(count == 1)
        totals["uniquePanel"] += count if len(values) == 1 else 0
        totals["uniquePanelIncludingBlank"] += (
            count if len(values) == 1 and word != blank else 0
        )
        totals["uniqueOriginIncludingBlank"] += int(count == 1 and word != blank)
        totals["bestOriginCorrect"] += 1
        totals["bestPanelCorrect"] += max(values.values())
        totals["matchesBlank"] += count if word == blank else 0
        totals["silentRelease"] += count if not word[0] else 0
        sizes[f"{count} origins / {len(values)} panel values"] += count
    return totals, sizes


def cases(row, hub, menu, trials, panel, out):
    depth = 6
    groups = ambiguity(menu, depth)
    for word, donors in groups.items():
        previous = [u for u in range(N) if menu[u][:depth] == list(word[:-1])]
        values = sorted({panel[u] for u in donors})
        before = sorted({panel[u] for u in previous})
        want = []
        if len(values) == 1 and len(before) > 1:
            want.append("sixthResolvesPanel")
        if len(donors) == 1 and len(previous) > 1:
            want.append("sixthResolvesOrigin")
        if len(donors) > 1 and len(values) == 1:
            want.append("panelOnly")
        if len(values) > 1 and any(word):
            want.append("ambiguousAtSix")
        for label in want:
            if label not in out:
                out[label] = dict(
                    seed=row["seed"],
                    reverse=row["reverse"],
                    hub=hub,
                    words=[list(bytes.fromhex(w)) for w in word],
                    donors=donors,
                    panelValues=values,
                    afterFive=previous,
                    panelAfterFive=before,
                )
                if label == "sixthResolvesPanel":
                    entries = []
                    for src in previous:
                        raw = trials[src][0]
                        prior = bytes.fromhex(row["books"][hub] + "".join(raw[:6]))
                        sixth = bytes.fromhex(raw[6])
                        credit = sum((w & 7) >= 3 for w in prior)
                        entries.append(
                            dict(
                                donor=src,
                                panel=panel[src],
                                openingEntry=len(prior),
                                openingCredit=credit,
                                closingEntry=len(prior) + len(sixth),
                                closingCredit=credit + sum((w & 7) >= 3 for w in sixth),
                                word=list(bytes(w & 7 for w in sixth)),
                            )
                        )
                    out[label]["sixthChallenge"] = entries


def check():
    cal, freeze, native = (
        read("calibration.json.gz"),
        read("forecasts.json.gz"),
        read("books.json.gz"),
    )
    assert freeze == forecast(cal)
    assert sha256(packed(freeze)).hexdigest() == native["predictionSHA256"]
    panel, gen = calibrate_panel(cal["near"])
    assert [(r["seed"], r["reverse"]) for r in cal["openings"]] == [
        (s, v) for s in range(5000, 5064) for v in (False, True)
    ]
    count, sizes = defaultdict(Counter), defaultdict(Counter)
    examples = {}
    nshots = nblanks = 0
    for row, rigs, pred in zip(cal["openings"], native["panels"], freeze, strict=True):
        for hub, (trials, menu) in enumerate(zip(rigs, pred, strict=True)):
            assert hub in (0, 1) and len(menu) == len(trials) == N + 1
            local0 = len(bytes.fromhex(row["books"][hub]))
            for u, (words, stamps), expected in zip(DONORS, trials, menu, strict=True):
                assert len(words) == 8 and list(map(directions, words)) == expected
                release = bytes.fromhex(words[0])
                assert bool(release and (release[0] & 7) < 3) == (u == hub)
                by_date = defaultdict(list)
                date = local0
                for i, w in enumerate(words):
                    if i or u == hub:
                        by_date[date].append(1)
                    date += len(bytes.fromhex(w))
                    if i:
                        assert w
                assert stamps == [[k, v] for k, v in by_date.items()]
                nshots += u is not None
                nblanks += u is None
            for d in range(7):
                groups = ambiguity(menu, d)
                totals, hist = summary(groups, panel, tuple(menu[-1][: d + 1]))
                for section in (
                    "all",
                    f"hub{hub}/" + ("reverse" if row["reverse"] else "standard"),
                ):
                    count[section, d].update(totals)
                    sizes[section, d].update(hist)
            cases(row, hub, menu, trials, panel, examples)
    assert nshots == 9728 and nblanks == 256
    output = {
        section: [
            dict(
                depth=d,
                **count[section, d],
                ambiguityHistogram=dict(sorted(sizes[section, d].items())),
            )
            for d in range(7)
        ]
        for section in sorted({name for name, _ in count})
    }
    return dict(
        releases=nshots,
        blanks=nblanks,
        forecastSHA256=native["predictionSHA256"],
        parityAtSite=panel,
        maximalSupports=gen["maximalSupports"],
        counts=output,
        examples=examples,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    data = check()
    out = json.dumps(data, indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(out)
    assert out == path.read_text()
    print("queries   certain panel / origin   matches blank (of 9,728)")
    for r in data["counts"]["all"]:
        print(r["depth"], r["uniquePanel"], r["uniqueOrigin"], r["matchesBlank"])
