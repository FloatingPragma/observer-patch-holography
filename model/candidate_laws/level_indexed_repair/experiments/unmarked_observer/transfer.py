"""Apply the fixed 155-entry reader after a prior release from station 8."""

import argparse
from bisect import bisect_left
from collections import Counter
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bulk_read as trained
from bulk_acquire import cold_bank, paying_sides, readers, read_exposure, settle
from held import PLANS

LENGTH = 155


def calibration():
    profiles, rules = trained.single_source_calibration()
    dictionary = {}
    baseline = {}
    for row in trained.records(178):
        start = profiles[row["tag"]]
        word = bytes.fromhex(row["local"]["0"])[:LENGTH]
        dictionary[trained.project(word, "binary")] = start
        baseline[row["tag"]] = row["held"]
    assert len(dictionary) == len(profiles) == 1944
    return profiles, rules, dictionary, baseline


def frozen_forecast(word, dictionary, rules):
    bits = trained.project(word, "binary")
    if len(bits) != LENGTH or bits not in dictionary:
        return None, None
    forecasts = [trained.predict(bits, p, dictionary, rules) for p in trained.PLANS]
    return dictionary[bits], forecasts


def acquire(seed):
    profiles, rules, dictionary, original_held = calibration()
    cold = cold_bank(seed)
    outlets, sides = readers(cold)
    familiar = seed in trained.SEEDS
    if familiar:
        openings = [(i, j) for s, i, j in profiles if s == seed]
    else:
        openings = [(0, 0)]
    result = []
    for i, j in openings:
        old = settle(cold, {0: i, 1: j})
        # On a new seed the control reads the original cold preparation.
        start = settle(old, {8: 1}) if familiar else old
        changed_key = paying_sides(start)
        if familiar:
            assert paying_sides(old) == profiles[seed, i, j]
        after = settle(start, {0: 178})
        offset = int(start.credit[0] + start.debit[0])
        book = after.words(0)[offset:]
        assert len(book) >= LENGTH
        word = book[:LENGTH].tobytes()
        guessed, forecast = frozen_forecast(word, dictionary, rules)
        actual = [
            read_exposure(after, settle(after, plan), outlets, sides)[0] for plan in PLANS
        ]
        assert all(sum(readout) == 4 for readout in actual)
        outcome = "noMatch" if forecast is None else (
            "exactBoth" if forecast == actual else "wrongJoint"
        )
        result.append(dict(
            opening=[i, j], initialSides=changed_key, localEntryStart=offset,
            creditStart=int(start.credit[0]), compactPrefix=word.hex(),
            reenters=changed_key in rules, inferredSides=guessed, forecast=forecast,
            readout=actual, verdict=outcome,
            comparedWithUnperturbed=(
                [a == b for a, b in zip(actual, original_held[seed, i, j])]
                if familiar else None),
        ))
    return result


def summarize(rows):
    return dict(
        preparations=len(rows),
        reentering=sum(r["reenters"] for r in rows),
        newSides=len({r["initialSides"] for r in rows if not r["reenters"]}),
        byMembershipAndForecast=dict(sorted(Counter(
            ("inMenu/" if r["reenters"] else "outOfMenu/") + r["verdict"] for r in rows
        ).items())),
        bothMatchOriginal=sum(r["comparedWithUnperturbed"] == [True, True] for r in rows),
        matchesPerPlan=[sum(r["forecast"] is not None and r["forecast"][k] == r["readout"][k]
                            for r in rows) for k in range(2)],
        correctSideIdentity=sum(r["inferredSides"] == r["initialSides"] for r in rows),
    )


def combined_report():
    profiles, _, dictionary, original_held = calibration()
    owner = {profile: list(tag) for tag, profile in profiles.items()}
    records = []
    for seed in trained.SEEDS:
        bank = trained.load(HERE / f"transfer-{seed}.json.gz")
        assert bank["summary"] == summarize(bank["records"])
        records.extend(dict(r, seed=seed) for r in bank["records"])
    examples = {}
    reject_entries = []
    ordered = sorted(dictionary)
    for rec in records:
        kind = ("inMenu/" if rec["reenters"] else "outOfMenu/") + rec["verdict"]
        bits = trained.project(bytes.fromhex(rec["compactPrefix"]), "binary")
        at = None
        if bits not in dictionary:
            # In lexical order the closest prefix match is adjacent to the
            # insertion point. One further actual bit excludes every opening.
            pos = bisect_left(ordered, bits)
            nearby = ordered[max(0, pos - 1):pos + 1]
            at = max(next(k for k, pair in enumerate(zip(bits, w), 1)
                          if pair[0] != pair[1]) for w in nearby)
            reject_entries.append(at)
        if kind in examples:
            continue
        tag = rec["seed"], *rec["opening"]
        examples[kind] = dict(
            originalOpening=tag,
            matchedOpening=owner.get(rec["inferredSides"]),
            ownReceiptClock=[rec["creditStart"], rec["creditStart"] + sum(bits)],
            earliestOffMenuEntry=at,
            ownCreditAtFirstRejection=rec["creditStart"] + sum(bits[:at]) if at else None,
            compactPrefix=rec["compactPrefix"],
            forecast=rec["forecast"], actualReadings=rec["readout"],
            originalReadings=original_held[tag],
        )
    return dict(
        fixedLocalEntries=LENGTH, initialFundingAt8=1, laterFundingAt0=178,
        fourUnitSettingsAt0_1_8=[[2, 1, 1], [1, 2, 1]], outlets=list(range(32, 38)),
        totals=summarize(records), examples=examples,
        frozenReaderDecisions={
            verdict: sum(r["verdict"] == verdict for r in records)
            for verdict in ("noMatch", "exactBoth", "wrongJoint")
        },
        firstRejectedEntryRange=[min(reject_entries), max(reject_entries)] if reject_entries else None,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_mutually_exclusive_group(required=True)
    actions.add_argument("--seed", type=int, choices=(*trained.SEEDS, 1913, 1931))
    actions.add_argument("--summary", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.summary:
        result = combined_report()
        text = json.dumps(result, indent=2) + "\n"
        path = HERE / "transfer-summary.json"
        if args.write:
            path.write_text(text)
        else:
            assert path.read_text() == text
        print(json.dumps(result["totals"]))
        return
    if args.seed not in trained.SEEDS:
        for seed in trained.SEEDS:
            previous = trained.load(HERE / f"transfer-{seed}.json.gz")
            if not all(r["reenters"] for r in previous["records"]):
                parser.error("Cold controls require every source-8 perturbation to re-enter")
    rows = acquire(args.seed)
    result = dict(seed=args.seed, summary=summarize(rows), records=rows)
    raw = json.dumps(result, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / f"transfer-{args.seed}.json.gz"
    if args.write:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw
    print(args.seed, json.dumps(result["summary"], sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
