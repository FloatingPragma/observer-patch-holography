"""Calibrate two-door order votes on 1501, then identify the held single responders."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import accumulate, permutations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
two = run_path(str(BASE / "read_two.py"))
lab = two["lab"]
DOORS = two["SENSORS"]
N, RELEASE = two["END"], two["RELEASE"]


def sign(v):
    return (v > 0) - (v < 0)


def counts(bins):
    traces = [list(accumulate([slot.count(door) for slot in bins])) for door in DOORS]
    result = list(zip(*traces, strict=True))
    assert sum(result[-1]) == sum(map(len, bins))
    return result


def read(data, seed, m):
    arms = data[f"{seed}/{m}"]
    sites = lab["site_books"](seed, m)
    # Existing incidence and the two remote comparison ledgers establish the true answer.
    checked, _ = two["measure"](sites, arms)
    assert checked["responses"]["1"]["replied"] == [13]
    assert checked["responses"]["2"]["replied"] == [51]
    words = [
        lab["observer"](sites, lab["book"](arms[str(k)]["words"]), 47, 70, budget=N)[0]
        for k in range(4)
    ]
    return words, [counts(w) for w in words]


def pick(tapes, end, orientation):
    def strictly_below(left, right):
        different = False
        for (x, y), (u, v) in zip(left[RELEASE:end], right[RELEASE:end], strict=True):
            if x > u or y > v:
                return False
            different |= x < u or y < v
        return different

    order = [[strictly_below(a, b) for b in tapes] for a in tapes]
    bottom = [k for k, row in enumerate(order) if sum(row) == 3]
    top = [k for k, col in enumerate(zip(*order, strict=True)) if sum(col) == 3]
    if not bottom or not top:
        return None
    low, high = bottom[0], top[0]
    a, b = (k for k in range(4) if k not in (low, high))
    ranks = tuple(
        (sign(x0 - x1), sign(y0 - y1))
        for (x0, y0), (x1, y1) in zip(
            tapes[a][RELEASE:end], tapes[b][RELEASE:end], strict=True
        )
    )
    votes = sum(x - y for x, y in ranks)
    if votes == 0:
        return (low, None, high)
    return low, a if orientation * votes > 0 else b, high


def evaluation(books, end, orientation):
    out = Counter()
    for words, tapes in books:
        result = pick(tapes, end, orientation)
        if result is None:
            label = "extremesUnresolved"
        else:
            low, ans, high = result
            assert (low, high) == (0, 3)
            label = (
                "singleTie" if ans is None else ("correct" if ans == 1 else "reversed")
            )
        out[label] += 1
        # Erase every label from the rule input and test all orders of the four books.
        for p in permutations(range(4)):
            got = pick([tapes[j] for j in p], end, orientation)
            recovered = (
                None if got is None else tuple(None if j is None else p[j] for j in got)
            )
            assert recovered == result
    return dict(out)


def orientation_for(books):
    scores = {k: evaluation(books, N, k).get("correct", 0) for k in (1, -1)}
    assert scores[1] != scores[-1]
    return max(scores, key=scores.get)


def diagnostics(books):
    observed = defaultdict(list)
    first = Counter()
    for m, (words, tapes) in enumerate(books):
        for a, b in ((1, 2), (2, 1)):
            rank = tuple(
                tuple(sign(x - y) for x, y in zip(left, right, strict=True))
                for left, right in zip(
                    tapes[a][RELEASE:], tapes[b][RELEASE:], strict=True
                )
            )
            observed[rank].append((m, a))
        chosen = []
        for a in (1, 2):
            dates = [
                next(
                    (i for i in range(RELEASE, N) if tapes[a][i][j] > tapes[0][i][j]), N
                )
                for j in (0, 1)
            ]
            chosen.append(sign(dates[1] - dates[0]))
        outcome = sign(chosen[0] - chosen[1])
        first[{1: "nearestFirst", 0: "tie", -1: "reversed"}[outcome]] += 1
    collisions = []
    for profile, labels in observed.items():
        if len({a for m, a in labels}) == 2:
            collision = [next((m, k) for m, k in labels if k == v) for v in (1, 2)]
            collisions.append(dict(assignments=collision, ordersAtMarks=profile))
    return dict(
        firstExcessOrdering=dict(first),
        rankHistories=len(observed),
        bestLocallyLabeledSingles=sum(
            max(Counter(k for m, k in obs).values()) for obs in observed.values()
        ),
        outOf=32,
        oppositeRankExample=next(iter(collisions), None),
    )


def acquire(file, seed):
    data = lab["load"](BASE / file)
    return [read(data, seed, m) for m in range(16)]


def run(training_only):
    train = acquire("two-targets.json.gz", 1501)
    orient = orientation_for(train)
    valid = [
        end
        for end in range(RELEASE + 1, N + 1)
        if evaluation(train, end, orient) == {"correct": 16}
    ]
    early = min(valid, default=N)

    def grade(books):
        return dict(
            early=evaluation(books, early, orient),
            end=evaluation(books, N, orient),
            **diagnostics(books),
        )

    out = dict(
        calibrationOpening=1501,
        positiveNames13=orient == 1,
        earlyMark=early,
        allTrainingCorrectAtEarly=bool(valid),
        cases={"1501": grade(train)},
    )
    if not training_only:
        for s in (1502, 1503):
            out["cases"][str(s)] = grade(acquire("held-two-targets.json.gz", s))
    return out


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--training-only", action="store_true")
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Assertions required")
    result = run(args.training_only)
    raw = json.dumps(result, indent=2) + "\n"
    fn = HERE / ("training.json" if args.training_only else "readings.json")
    if args.record:
        fn.write_text(raw)
    assert fn.read_text() == raw
    print({k: (v["early"], v["end"]) for k, v in result["cases"].items()})
