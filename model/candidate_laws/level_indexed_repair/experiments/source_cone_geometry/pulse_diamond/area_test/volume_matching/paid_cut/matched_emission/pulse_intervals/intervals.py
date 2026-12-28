"""Recover pulse intervals from the first receipt of each tag on each observer's clock."""

import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
# Use the common pulse reader for bilateral ticket identities.
from read import CUT, MATERIAL, after_source, book, incidence, load  # noqa: E402

NAMED = (45, 66, 312, 444, 564, 724)
GROUPS = {0: (688, 689, 690), 1: (688, 689), 2: (689, 690)}


def first_readings(records, flags):
    readings = {}
    for home, entry, credit, op, ticket, payload in records:
        if op < 3:
            continue
        for flag in flags:
            if payload & flag:
                readings.setdefault((home, flag), (entry, credit, ticket))
    return readings


def arm(placement, door, raw, state, original):
    ordinals = GROUPS[door]
    flags = [1 << j for j in range(len(ordinals))]
    result = None
    for reverse in (0, 1):
        words = book(raw[f"{placement}/{door}/{reverse}"])
        assert words.keys() == original.keys()
        assert all(
            bytes(x & 7 for x in v) == bytes(x & 7 for x in original[h])
            for h, v in words.items()
        )
        events, _, _, issued, received, _, _ = incidence(state, words)
        bits = flags[::-1] if reverse else flags
        firsts = first_readings(events, bits)
        emitted = [events[issued[(434, door, n)]][1:3] for n in ordinals]
        payee = state[434]["near"][door]
        for n, flag in zip(ordinals, bits, strict=True):
            at = events[received[(434, door, n)]]
            assert at[0] == payee and firsts[payee, flag] == at[1:3] + (at[4],)
        arr = {h: [firsts.get((h, i)) for i in bits] for h in state}
        reading = emitted, arr
        if result is not None:
            assert result == reading
        result = reading
    return result


def gap(trace, i, j):
    if trace[i] is None or trace[j] is None:
        return None
    return trace[j][1] - trace[i][1]


def summary():
    src = load(CUT / "nested_sources/books-202-1501.json.gz")
    raw = load(HERE / "trains.json.gz")
    archive = load(MATERIAL / "paired-1501.json.gz")
    sites = {int(k): v for k, v in src["sites"].items()}
    out = {}
    for door, ordinals in GROUPS.items():
        arms = []
        for m in (10, 11):
            state = after_source(
                sites, book(src["modes"]["location"]["runs"][str(m)]["words"])
            )
            original = book(archive[str(m)]["11+10"])
            arms.append(arm(m, door, raw, state, original))
        emitted = [x[0] for x in arms]
        arrivals = [x[1] for x in arms]
        pairs = {}
        for i, j in combinations(range(len(ordinals)), 2):
            spans = [row[j][1] - row[i][1] for row in emitted]
            key = f"{ordinals[i]}-{ordinals[j]}"
            if spans[0] <= 0 or spans[0] != spans[1]:
                pairs[key] = {"emissionGaps": spans, "eligible": False}
                continue
            counts = Counter()
            examples = {}
            for h in sorted(sites):
                gaps = [gap(a[h], i, j) for a in arrivals]
                if any(g is None for g in gaps):
                    case = "missing at least one receipt"
                elif min(gaps) < 0:
                    case = "reversed in at least one placement"
                elif min(gaps) == 0:
                    case = "coarrival in at least one placement"
                else:
                    case = (
                        "changed positive interval"
                        if gaps[0] != gaps[1]
                        else "equal positive interval"
                    )
                counts[case] += 1
                if case not in examples:
                    examples[case] = dict(
                        home=h,
                        gaps=gaps,
                        receipts=[[a[h][i], a[h][j]] for a in arrivals],
                    )
            pairs[key] = dict(
                eligible=True,
                emissionGaps=spans,
                counts=dict(counts),
                examples=examples,
            )
        out[door] = dict(
            emissions=emitted,
            pairs=pairs,
            registered={h: [a[h] for a in arrivals] for h in NAMED},
        )
    return dict(workingSites=len(sites), doors=out)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    opt = cli.parse_args()
    if not __debug__:
        cli.error("verification requires assertions")
    expected = HERE / "intervals.json"
    data = json.dumps(summary(), sort_keys=True, indent=2) + "\n"
    if opt.record:
        expected.write_text(data)
    assert data == expected.read_text()
