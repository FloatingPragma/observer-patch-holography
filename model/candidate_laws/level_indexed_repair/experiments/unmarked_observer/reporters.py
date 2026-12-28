"""Find which reporters forecast both four-unit readouts after one 16-unit admission."""

from collections import defaultdict
from functools import reduce
from itertools import combinations
from operator import and_
import argparse
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
TRAINING = HERE.parent / "three_source"
SITES = range(38)
SEEDS = (1879, 1901)
PLANS = ((1, 1, 2, 4), (1, 2, 2, 4))  # singleton masks for source 0, 1, 8 in this order


def read(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)


def enroll():
    singles = {}
    by_seed = {}
    for seed in SEEDS:
        entries = read(TRAINING / f"census-{seed}.json.gz")["entries"]
        ids = {}
        for i, j, key, next0, next1, counts in entries:
            assert key not in singles
            ids[i, j] = key
            rule = {}
            for slot, after in [(1, next0), (2, next1), (4, None)]:
                assert sum(counts[slot]) == 1
                rule[slot] = counts[slot].index(1), after
            singles[key] = rule
        enrolled = []
        for i, j, successor, words, counts in read(HERE / f"reporters-{seed}.json.gz"):
            key = ids[i, j]
            for _ in range(16):
                _, key = singles[key][1]
            assert key == successor
            # Forecast using calibrated single-release data before comparing
            # either exposure to its actual held result.
            predictions = []
            for plan in PLANS:
                state = successor
                out = [0] * 6
                for src in plan:
                    outlet, state = singles[state][src]
                    out[outlet] += 1
                predictions.append(tuple(out))
            assert tuple(predictions) == tuple(map(tuple, counts))
            raw = tuple(bytes.fromhex(w) for w in words)
            assert len(raw) == 38 and all(all(op < 6 for op in w) for w in raw)
            enrolled.append(
                dict(
                    id=(seed, i, j),
                    key=successor,
                    words=raw,
                    forecast=tuple(predictions),
                )
            )
        assert len(enrolled) == len({r["key"] for r in enrolled}) == 972
        by_seed[seed] = enrolled
    assert len(singles) == 1944
    return by_seed


def directed_conflicts(rows):
    # Each bit indexes a pair (true i, alternative j). A shorter complete
    # record remains compatible with every longer alternative extending it.
    n = len(rows)
    offset = (n + 7) // 8
    outputs = defaultdict(int)
    for i, r in enumerate(rows):
        outputs[r["forecast"]] |= 1 << i
    full = (1 << n) - 1
    differing = int.from_bytes(
        b"".join(
            (full ^ outputs[r["forecast"]]).to_bytes(offset, "little") for r in rows
        ),
        "little",
    )
    conflicts = []
    for u in SITES:
        words = [r["words"][u] for r in rows]
        wanted = set(words)
        extending = defaultdict(int)
        for i, w in enumerate(words):
            for k in range(len(w) + 1):
                p = w[:k]
                if p in wanted:
                    extending[p] |= 1 << i
        bad = [extending[w] & ~(1 << i) for i, w in enumerate(words)]
        conflicts.append(
            int.from_bytes(
                b"".join(v.to_bytes(offset, "little") for v in bad), "little"
            )
        )
    return conflicts, differing, 8 * offset


def stats(conflicts):
    best_single = min((m.bit_count(), i) for i, m in enumerate(conflicts))
    pairs = [
        sites
        for sites in combinations(SITES, 2)
        if not conflicts[sites[0]] & conflicts[sites[1]]
    ]
    assert best_single[0] and pairs
    return dict(
        minimumSingleConflicts=best_single[0],
        closestSingle=best_single[1],
        workingPairs=pairs,
    )


def witness(rows, conflicts, stride, pair):
    if not conflicts:
        return None
    bit = (conflicts & -conflicts).bit_length() - 1
    i, j = divmod(bit, stride)
    a, b = rows[i], rows[j]
    info = []
    for s in pair:
        x, y = a["words"][s], b["words"][s]
        assert y.startswith(x)
        info.append(
            dict(
                station=s,
                firstEntries=len(x),
                secondEntries=len(y),
                firstCredits=sum(v >= 3 for v in x),
                secondCredits=sum(v >= 3 for v in y),
                positivePrefix=x.hex(),
            )
        )
    return dict(
        trueId=a["id"],
        alternativeId=b["id"],
        reporters=info,
        forecasts=[a["forecast"], b["forecast"]],
        sameSuccessor=a["key"] == b["key"],
    )


def analyze(rows, named=()):
    conflicts, different, stride = directed_conflicts(rows)
    data = dict(
        preparations=len(rows),
        successors=stats(conflicts),
        forecasts=stats([a & different for a in conflicts]),
    )
    controls = []
    for pair in named:
        m = reduce(and_, (conflicts[s] for s in pair))
        controls.append(
            dict(
                roster=pair,
                orderedPrefixAliases=m.bit_count(),
                differentForecasts=(m & different).bit_count(),
                witness=witness(rows, m & different or m, stride, pair),
            )
        )
    data["controls"] = controls
    return data


def local_stops(rows, station):
    # The shortest enrolled complete word on a path is an actual prefix
    # available on all its extensions. These shortest words form a prefix code.
    words = [r["words"][station] for r in rows]
    alphabet = set(words)
    labels = {
        w: next(w[:k] for k in range(len(w) + 1) if w[:k] in alphabet) for w in alphabet
    }
    return [labels[w] for w in words]


def least_caps(left, right, labels):
    # A local collector stops when either its prefix code recognizes a word
    # or its local quota is met. Search the two independently chosen quotas.
    amax = max(map(len, left))
    bmax = max(map(len, right))

    def works(a, b):
        seen = {}
        for x, y, z in zip(left, right, labels, strict=True):
            key = x[:a], y[:b]
            previous = seen.setdefault(key, z)
            if previous != z:
                return False
        return True

    assert works(amax, bmax)
    choices = []
    for a in range(amax + 1):
        if not works(a, bmax):
            continue
        lo, hi = 0, bmax
        while lo < hi:
            mid = (lo + hi) // 2
            if works(a, mid):
                hi = mid
            else:
                lo = mid + 1
        choices.append((a + lo, a, lo))
    _, a, b = min(choices)
    return a, b


def decode(rows, sites, focus):
    local = [local_stops(rows, s) for s in sites]
    targets = [r[focus] for r in rows]
    caps = least_caps(*local, targets)
    codes = [{w[:cap] for w in choices} for choices, cap in zip(local, caps)]
    for code in codes:
        for w in code:
            assert len(w) > 0 and all(w[:k] not in code for k in range(len(w)))
    train = defaultdict(set)
    for i, r in enumerate(rows):
        names = tuple(choices[i][:cap] for choices, cap in zip(local, caps))
        train[names].add(r["key"])
    expected = {r["key"]: r["forecast"] for r in rows}
    fixed_caps = [min(len(r["words"][s]) for r in rows) for s in sites]
    fixed_outcomes = defaultdict(set)
    early_stops = [0, 0]
    worst = (-1, None)
    correct = 0
    for r in rows:
        names = tuple(
            next(w[:k] for k in range(1, len(w) + 1) if w[:k] in code)
            for w, code in zip((r["words"][s] for s in sites), codes)
        )
        fixed_key = tuple(r["words"][s][:k] for s, k in zip(sites, fixed_caps))
        fixed_outcomes[fixed_key].add(r["forecast"])
        for role, (word, cap) in enumerate(zip(names, caps)):
            early_stops[role] += len(word) < cap
        candidates = train[names]
        predicted = {expected[k] for k in candidates}
        assert len(predicted) == 1 and predicted.pop() == r["forecast"]
        if focus == "key":
            assert candidates == {r["key"]}
        correct += 1
        size = sum(map(len, names))
        if size > worst[0]:
            worst = (
                size,
                dict(
                    id=r["id"],
                    lengths=list(map(len, names)),
                    relativeCredits=[sum(v >= 3 for v in w) for w in names],
                    reports=[w.hex() for w in names],
                    forecasts=r["forecast"],
                ),
            )
    return dict(
        roster=sites,
        premise=focus,
        minimumCapSum=sum(caps),
        caps=caps,
        beforeCapByStation=early_stops,
        fixedGuaranteedCaps=fixed_caps,
        differingForecastGroupsOnFixedCaps=sum(
            len(out) > 1 for out in fixed_outcomes.values()
        ),
        jointReportPairs=len(train),
        largestCandidateCount=max(map(len, train.values())),
        correctPerDose=correct,
        maxTotalActuallyRead=worst[0],
        example=worst[1],
    )


def run():
    enrolled = enroll()
    training = analyze(enrolled[1879])
    first = training["successors"]["workingPairs"][0]
    assert first == (0, 7)
    hold = analyze(enrolled[1901], [first])
    rows = enrolled[1879] + enrolled[1901]
    pooled = analyze(rows, [first, (0, 9), (0,), (0, 3, 5, 11)])
    placed = pooled["successors"]["workingPairs"]
    assert placed == [(0, 17), (3, 8)]
    assert pooled["forecasts"]["workingPairs"] == [(0, 9), *placed]
    decoders = [decode(rows, pair, "key") for pair in placed] + [
        decode(rows, (0, 9), "forecast")
    ]
    return dict(
        selection1879=training, held1901=hold, combined=pooled, prefixCodes=decoders
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    report = run()
    target = HERE / "reporters-readings.json"
    text = json.dumps(report, indent=2) + "\n"
    if args.record:
        target.write_text(text)
    assert json.loads(target.read_bytes()) == json.loads(text)
    for v in report["prefixCodes"]:
        print(v["roster"], v["caps"], v["correctPerDose"], v["maxTotalActuallyRead"])
