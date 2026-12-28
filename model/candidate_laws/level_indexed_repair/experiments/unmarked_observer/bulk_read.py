"""Test what stationed observers can forecast from a single unmarked bulk pulse."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SEEDS = (1879, 1901)
PLANS = ((1, 1, 2, 4), (1, 2, 2, 4))  # Source masks for (0,0,1,8) and (0,1,1,8).


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def records(dose):
    return [
        dict(record, tag=(seed, *record["preparation"]))
        for seed in SEEDS
        for record in load(HERE / f"bulk-{dose}-{seed}.json.gz")
    ]


def single_source_calibration():
    """Use only the three solo outcomes and the successors for sources 0 and 1."""
    profiles, rules = {}, {}
    for seed in SEEDS:
        for i, j, key, next0, next1, counts in load(
            HERE.parent / "three_source" / f"census-{seed}.json.gz"
        )["entries"]:
            assert key not in rules
            profiles[seed, i, j] = key
            rules[key] = {
                m: (counts[m].index(1), v)
                for m, v in ((1, next0), (2, next1), (4, None))
            }
    remaining = set(rules)
    periods = Counter()
    while remaining:
        start = next(iter(remaining))
        position = start
        size = 0
        while position in remaining:
            remaining.remove(position)
            position = rules[position][1][1]
            size += 1
        assert position == start
        periods[size] += 1
    assert periods == {162: 12}
    return profiles, rules


def project(raw, alphabet):
    if alphabet == "signed":
        return raw
    if alphabet == "opcode":
        return bytes(b & 7 for b in raw)
    if alphabet == "binary":
        return bytes((b & 7) >= 3 for b in raw)
    raise ValueError(alphabet)


def prefix_free(words):
    # A local reader without a silence cue must decide by the end of the
    # shortest enrolled complete word on its branch. Longer words beginning
    # with that word get the same answer. This code attains that bound.
    lexicon = set(words)
    code = {
        w: next(w[:i] for i in range(len(w) + 1) if w[:i] in lexicon) for w in lexicon
    }
    leaves = sorted(set(code.values()))
    assert all(not b.startswith(a) for a, b in zip(leaves, leaves[1:]))
    return [code[w] for w in words]


def classify(keys, targets):
    groups = defaultdict(list)
    for i, k in enumerate(keys):
        groups[k].append(i)
    conflicts = []
    upper = 0
    for group in groups.values():
        frequencies = Counter(targets[i] for i in group)
        upper += max(frequencies.values())
        if len(frequencies) > 1:
            a = group[0]
            b = next(i for i in group if targets[i] != targets[a])
            conflicts.append((a, b))
    return dict(
        classes=len(groups),
        conflictingClasses=len(conflicts),
        maximumCorrectJointAnswers=upper,
    ), conflicts


def summarize_small(rows):
    targets = [tuple(map(tuple, r["held"])) for r in rows]
    raw = {u: [bytes.fromhex(r["local"][str(u)]) for r in rows] for u in (0, 3, 5, 11)}
    settings = [(0, *s) for n in range(4) for s in combinations((3, 5, 11), n)]
    out = []
    examples = {}
    for alphabet in ("binary", "opcode", "signed"):
        words = {u: [project(w, alphabet) for w in column] for u, column in raw.items()}
        stopping = {u: prefix_free(w) for u, w in words.items()}
        for sites in settings:
            full = list(zip(*(words[u] for u in sites)))
            local = list(zip(*(stopping[u] for u in sites)))
            fixed_lengths = [min(map(len, words[u])) for u in sites]
            fixed = [tuple(w[:n] for w, n in zip(key, fixed_lengths)) for key in full]
            joined = [(*key, tuple(r["bulkCounts"])) for key, r in zip(full, rows)]
            d, conflicts = classify(full, targets)
            details = dict(
                stations=list(sites),
                alphabet=alphabet,
                completeBooks=d,
                independentLocalStops=classify(local, targets)[0],
                fixedLengths=fixed_lengths,
                fixedPrefix=classify(fixed, targets)[0],
                wholeBooksAndSixCollectionCounts=classify(joined, targets)[0],
            )
            if alphabet == "signed" and sites in ((0,), (0, 11), (0, 3, 5, 11)):
                a, b = conflicts[0]
                examples["+".join(map(str, sites))] = dict(
                    preparations=[rows[i]["tag"] for i in (a, b)],
                    sameCompleteSignedBooks={
                        str(u): rows[a]["local"][str(u)] for u in sites
                    },
                    actualBulkCounts=[rows[i]["bulkCounts"] for i in (a, b)],
                    actualFourUnitReadings=[rows[i]["held"] for i in (a, b)],
                )
                assert all(
                    rows[a]["local"][str(u)] == rows[b]["local"][str(u)] for u in sites
                )
            out.append(details)
    return dict(tests=out, equalBooksWithDifferentRealHeldReadings=examples)


def predict(word, plan, dictionary, rules):
    """Blind interface: local prefix, intended release, and fixed calibrations."""
    position = dictionary[word]
    for _ in range(16):
        position = rules[position][1][1]
    counts = [0] * 6
    for mask in plan:
        dest, position = rules[position][mask]
        counts[dest] += 1
    return counts


def held_single(rows, profiles, rules, alphabet):
    words = [project(bytes.fromhex(r["local"]["0"]), alphabet) for r in rows]
    low, high = 0, min(map(len, words))
    assert len({w[:high] for w in words}) == len(rows)
    while high - low > 1:
        mid = (low + high) // 2
        if len({w[:mid] for w in words}) == len(rows):
            high = mid
        else:
            low = mid
    dictionary = {word[:high]: profiles[row["tag"]] for word, row in zip(words, rows)}
    # Order and labels are calibration metadata. Predict receives neither.
    correct = 0
    for i in reversed(range(len(rows))):
        forecasts = [
            predict(words[i][:high], plan, dictionary, rules) for plan in PLANS
        ]
        correct += sum(a == b for a, b in zip(forecasts, rows[i]["held"]))
    assert correct == len(rows) * 2
    targets = [tuple(map(tuple, r["held"])) for r in rows]
    previous, conflicts = classify([w[:low] for w in words], targets)
    a, b = conflicts[0]
    distinction = []
    for i in (a, b):
        ops = [v & 7 for v in bytes.fromhex(rows[i]["local"]["0"])]
        receipts = [int(v >= 3) for v in ops]
        distinction.append(
            dict(
                tag=rows[i]["tag"],
                subsequentLocalEntry=high,
                direction="received" if receipts[low] else "paid",
                ownCreditIncreaseBefore=sum(receipts[:low]),
                ownCreditIncreaseAfter=sum(receipts[:high]),
                doorOpcode=ops[low],
                measured=rows[i]["held"],
            )
        )
    return dict(
        alphabet=alphabet,
        shortestFixedLocalPrefix=high,
        minimumAvailable=min(map(len, words)),
        maximumAvailable=max(map(len, words)),
        correct=correct,
        oneShorter=previous,
        example=dict(commonPrefix=words[a][:low].hex(), localReadings=distinction),
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    small, large = records(16), records(178)
    assert all(
        a["tag"] == b["tag"] and a["held"] == b["held"]
        for a, b in zip(small, large, strict=True)
    )
    assert len(small) == len(large) == 1944
    profiles, rules = single_source_calibration()
    output = dict(
        profiles=len(profiles),
        closingPeriod=162,
        closingStatesVerifiedBothDoses=len(small),
        dose16=summarize_small(small),
        dose178=[held_single(large, profiles, rules, a) for a in ("binary", "opcode")],
    )
    raw = json.dumps(output, indent=2) + "\n"
    dest = HERE / "bulk-readings.json"
    if args.write:
        dest.write_text(raw)
    else:
        assert dest.read_text() == raw
    for r in output["dose178"]:
        print(
            r["alphabet"],
            r["shortestFixedLocalPrefix"],
            r["correct"],
            "verified four-unit forecasts",
        )


if __name__ == "__main__":
    main()
