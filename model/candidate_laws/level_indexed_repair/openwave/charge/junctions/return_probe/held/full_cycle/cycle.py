"""Classify repeated local admissions from the previously calibrated observer books."""

import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from predict import DONORS, measured_hands, read, walk  # noqa: E402


@lru_cache(None)
def counts(word):
    return tuple(word.count(bytes([i])) for i in range(6))


def trajectory(near, priority, opening, donor, hub):
    hand = opening.copy()
    inlet = {u: 3 + j for j, u in enumerate(priority[hub]) if u >= 0}
    launch = bytes.fromhex(walk(near, inlet, hand, donor, hub))
    initial = hand.copy()
    records = tuple(
        bytes.fromhex(walk(near, inlet, hand, hub, hub)) for _ in range(162)
    )
    assert hand == initial and all(records)
    assert bytes.fromhex(walk(near, inlet, hand, hub, hub)) == records[0]
    return (launch, *records)


def readings(menu):
    totals = [counts(b"".join(t[1:])) for t in menu]
    assert set(totals) == {(140, 140, 140, 86, 86, 86)}
    return {
        "chronological": menu,
        "perAdmissionCounts": [tuple(counts(w) for w in t) for t in menu],
        "cycleTotalsWithLaunchWord": [(t[0], total) for t, total in zip(menu, totals)],
        "cycleTotals": totals,
    }


def first_diff(a, b):
    return next((i for i, (x, y) in enumerate(zip(a, b, strict=True)) if x != y), None)


def descriptor(seed, reverse, hubs, a, b):
    return {
        "seed": seed,
        "reverse": reverse,
        "hubs": list(hubs),
        "origins": [DONORS[a], DONORS[b]],
    }


def score(stats, signatures, parity):
    groups = defaultdict(list)
    for i, sig in enumerate(signatures):
        groups[sig].append(i)
    stats["menus"] += 1
    stats["sourceTrials"] += 38
    stats["distinctClasses"] += len(groups)
    stats["menusFullyResolved"] += len(groups) == 39
    stats["blankSeparated"] += len(groups[signatures[-1]]) == 1
    stats["donorsMatchingBlank"] += len(groups[signatures[-1]]) - 1
    stats["largestClass"] = max(stats["largestClass"], max(map(len, groups.values())))
    for g in groups.values():
        donors = [i for i in g if i != 38]
        stats["distinctDonorsIdentified"] += int(len(g) == 1 and bool(donors))
        stats["parcelIdentifiedIncludingBlank"] += (
            len(donors) if len({parity[i] for i in g}) == 1 else 0
        )


def calculate():
    cal = read("calibration.json.gz")
    near = cal["near"]
    parity = [
        *json.loads((HERE.parent / "readings.json").read_text())["parityAtSite"],
        0,
    ]
    stats = defaultdict(lambda: defaultdict(Counter))
    maxima = defaultdict(lambda: -1)
    examples = {}
    cycles = 0
    for row in cal["openings"]:
        seed, rev = row["seed"], row["reverse"]
        priority = cal["priority"][int(rev)]
        cold = measured_hands(row["books"], near, priority)
        menus = [
            readings([trajectory(near, priority, cold, d, h) for d in DONORS])
            for h in (0, 1)
        ]
        cycles += 2 * len(DONORS)
        for label, hubs in (("hub0", (0,)), ("hub1", (1,)), ("both", (0, 1))):
            settings = {}
            for meter in menus[0]:
                if len(hubs) == 1:
                    menu = menus[hubs[0]][meter]
                else:
                    pair = zip(menus[0][meter], menus[1][meter], strict=True)
                    menu = (
                        [tuple(zip(x, y, strict=True)) for x, y in pair]
                        if meter in ("chronological", "perAdmissionCounts")
                        else list(pair)
                    )
                settings[meter] = menu
                score(stats[label][meter], menu, parity)
            for a, b in combinations(range(len(DONORS)), 2):
                desc = None
                for meter in ("chronological", "perAdmissionCounts"):
                    sig = settings[meter]
                    diff = first_diff(sig[a], sig[b])
                    key = f"{label}/{meter}"
                    if diff is None:
                        if meter == "chronological" and key + "/equal" not in examples:
                            examples[key + "/equal"] = descriptor(seed, rev, hubs, a, b)
                    elif diff > maxima[key]:
                        maxima[key] = diff
                        if meter == "chronological":
                            desc = descriptor(seed, rev, hubs, a, b)
                            examples[key + "/latest"] = dict(
                                **desc, firstDifference=diff
                            )
                    if (
                        meter == "chronological"
                        and diff is not None
                        and settings["cycleTotalsWithLaunchWord"][a]
                        == settings["cycleTotalsWithLaunchWord"][b]
                        and key + "/aggregateNull" not in examples
                    ):
                        examples[key + "/aggregateNull"] = dict(
                            **descriptor(seed, rev, hubs, a, b), firstDifference=diff
                        )
    return {
        "sourceAndBlankCycles": cycles,
        "counts": stats,
        "lastFirstDifferences": dict(maxima),
        "selectedCases": examples,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    arg = cli.parse_args()
    report = calculate()
    serialized = json.dumps(report, sort_keys=True, indent=2) + "\n"
    path = HERE / "readings.json"
    if arg.record:
        path.write_text(serialized)
    assert path.read_text() == serialized
    print(
        json.dumps(
            {
                "cycles": report["sourceAndBlankCycles"],
                "last": report["lastFirstDifferences"],
                "examples": report["selectedCases"],
            }
        )
    )
