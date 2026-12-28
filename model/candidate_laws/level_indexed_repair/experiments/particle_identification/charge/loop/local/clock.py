"""Predict both increments at fixed local credit counts, without an end-of-run signal."""

from collections import Counter
from functools import cache
from itertools import product
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from check import (  # noqa: E402
    packet,
    calibration,
    calibrate,
    initial_hands,
    forecast,
    identify,
    verify,
)

WHEN = {
    32674305: (5, 7, 8, 10, 11, 13, 14, 19),
    32674313: (10, 19, 20, 22),
    32674321: (5, 10, 12, 13, 14, 16, 17),
}
TIMES = [(u, i) for u, clocks in WHEN.items() for i in clocks]


def clock(words):
    issues = 0
    result = []
    for w in words:
        assert w < 6
        if w < 3:
            issues += 1
        else:
            result.append(issues)
    return tuple(result)


def report(dates):
    return tuple(dates[u][i - 1] for u, i in TIMES)


def timestamps(*stages):
    return {
        u: clock(b"".join(bytes.fromhex(s["books"].get(str(u), "")) for s in stages))
        for u in WHEN
    }


def minimum(observations, labels):
    """Each differently labelled pair requires at least one distinguishing sample."""
    constraints = set()
    for i, row in enumerate(observations):
        for j in range(i):
            if labels[i] != labels[j]:
                mask = sum(
                    1 << n
                    for n, (a, b) in enumerate(zip(row, observations[j], strict=True))
                    if a != b
                )
                assert mask
                constraints.add(mask)
    minimal = []
    for union in sorted(constraints, key=lambda c: (c.bit_count(), c)):
        if not any(c & union == c for c in minimal):
            minimal.append(union)

    @cache
    def cost(required):
        if not required:
            return 0
        first = required[0]
        sizes = []
        while first:
            bit = first & -first
            first -= bit
            sizes.append(1 + cost(tuple(c for c in required if not c & bit)))
        return min(sizes)

    assert len(minimal) == 65 and cost(tuple(minimal)) == len(TIMES) == 19


def paid_before(case):
    return {int(k) for stage in (*case["stages"], case["task"]) for k in stage["books"]}


def check_controls(ref, held, decoder, labels):
    two = packet(HERE / "priority.json.gz")
    for key, row in two["shots"].items():
        pair = (int(key), 33360898)
        old = held["shots"]["0/0"][f"{key}/33360898"]
        dates = timestamps(row["probe"])
        assert dates == timestamps(old["probe"])
        assert decoder[report(dates)] == labels[pair]
    test = packet(HERE / "early.json.gz")
    assert len(test["cases"]) == 11
    roster = test["roster"]
    counts = Counter()
    for key, trial in test["cases"].items():
        pair = tuple(map(int, key.split("/")))
        old = held["shots"]["0/0"][key]
        assert old["stages"] == [trial["flight"]] and old["task"] == trial["task"]
        early, rest = trial["early"], trial["rest"]
        assert (
            early["grants"] == [32674305]
            and sorted(early["grants"] + rest["grants"]) == ref["sites"]
        )
        stock = Counter(ref["parked"])
        hands = {}
        for stage in (trial["flight"], trial["task"]):
            verify(stage, roster, stock, hands)
        baseline, _ = verify(
            old["probe"], held["rosters"][0], stock.copy(), hands.copy()
        )
        one, _ = verify(early, roster, stock, hands)
        two, _ = verify(rest, roster, stock, hands)
        assert baseline == one + two
        dates = timestamps(early, rest)
        prior = timestamps(old["probe"])
        assert all(len(dates[u]) == len(prior[u]) for u in WHEN)
        counts["clock changed"] += dates != prior
        counts["report changed"] += report(dates) != report(prior)
        value = decoder.get(report(dates))
        if value is not None:
            assert (
                pair == (32674326, 32674332)
                and value == (1, 0)
                and labels[pair] == (1, 1)
            )
        counts[
            "absent"
            if value is None
            else "correct"
            if value == labels[pair]
            else "wrong"
        ] += 1
        print(key, report(dates) == report(prior), value, labels[pair])
    assert counts == {
        "clock changed": 11,
        "report changed": 11,
        "absent": 10,
        "wrong": 1,
    }
    print("Early assay", counts)


def main():
    ref = packet(HERE.parent / "books.json.gz")
    hands = initial_hands(ref)
    q, _ = calibrate(ref)
    labels = {p: tuple(q.get(u, 0) for u in p) for p in product(*calibration(ref))}
    decoder = {}
    assert set(WHEN) <= set(ref["sites"]) & set(ref["parked"])
    for pair, answer in labels.items():
        books = forecast(ref, pair, hands)
        reading = report({u: clock(books[u]) for u in WHEN})
        assert decoder.setdefault(reading, answer) == answer
    assert len(decoder) == 180
    obs = []
    complete = []
    reports = []
    held = packet(HERE.parent / "within.json.gz")
    cases = held["shots"]["0/0"]
    assert len(cases) == len(labels) + 1 == 248
    ranges = {u: [] for u in WHEN}
    for (a, b), answer in labels.items():
        case = cases[f"{a}/{b}"]
        assert not paid_before(case).intersection(WHEN)
        assert case["probe"]["grants"] == ref["sites"]
        dates = timestamps(case["probe"])
        for u, row in dates.items():
            ranges[u].append(len(row))
        r = report(dates)
        assert decoder[r] == answer
        reports.append(r)
        obs.append(tuple(k for u in WHEN for k in dates[u][:22]))
        complete.append(
            tuple(
                k for u, n in zip(WHEN, (23, 28, 23), strict=True) for k in dates[u][:n]
            )
        )
    assert [(min(ns), max(ns)) for ns in ranges.values()] == [
        (23, 27),
        (28, 33),
        (23, 27),
    ]
    scores = [
        identify(list(labels.values()), [row[:i] + row[i + 1 :] for row in reports])[1]
        for i in range(19)
    ]
    assert (min(scores), max(scores)) == (232, 246)
    earlier = [row[:21] + row[22:43] + row[44:65] for row in obs]
    assert identify(list(labels.values()), earlier)[1] == 235
    print("Single omissions", scores)
    minimum(complete, list(labels.values()))
    check_controls(ref, held, decoder, labels)
    print("Both increments on 247 pairs from 19 fixed readings by the 22nd credit.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
