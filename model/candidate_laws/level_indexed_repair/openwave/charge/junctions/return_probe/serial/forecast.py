"""Forecast complementary local words and the fixed remote contribution on serial banks."""

import argparse
from collections import Counter, defaultdict
import gzip
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "held"))
from predict import DONORS, measured_hands, walk  # noqa: E402


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def remote_length():
    book = load(
        HERE.parents[4] / "experiments/local_service/screening/books-1879.json.gz"
    )
    tape = bytes.fromhex(book["calibration"]["0"][1])
    counts = Counter(v & 7 for v in tape)
    assert sum(counts[k] for k in (0, 1, 2)) == sum(counts[k] for k in (3, 4, 5)) == 147
    return len(tape)


def menu(cal, row, audit=False):
    near, prio = cal["near"], cal["priority"][int(row["reverse"])]
    initial = measured_hands(row["books"], near, prio)
    inlet = [{u: 3 + j for j, u in enumerate(prio[h]) if u >= 0} for h in (0, 1)]
    result = []
    for d in DONORS:
        words = []
        for h in (0, 1):
            hand = initial.copy()
            launch = walk(near, inlet[h], hand, d, h)
            post = hand.copy()
            if h == 1 and audit:
                received = sum(
                    len(walk(near, inlet[h], hand, 0, h)) // 2 for _ in range(162)
                )
                assert hand == post and received == 294
            words.append(
                (launch, *(walk(near, inlet[h], hand, h, h) for _ in range(24)))
            )
        result.append(words)
    return result


def first(a, b):
    return next((i for i, (x, y) in enumerate(zip(a, b, strict=True)) if x != y), None)


def statistics(group):
    latest = (-1, None)
    last_second = (-1, None)
    counts = Counter()
    sizes = {}
    for row, m in group:
        classes = defaultdict(list)
        for i, (a, b) in enumerate(m):
            classes[a, b].append(i)
        counts["menus"] += 1
        counts["all39Distinct"] += len(classes) == 39
        counts["blankDistinct"] += len(classes[m[-1][0], m[-1][1]]) == 1
        counts["originsIdentified"] += sum(
            len(c) == 1 and c[0] < 38 for c in classes.values()
        )
        if len(classes) != 39:
            sizes[f"{row['seed']}/{int(row['reverse'])}"] = [
                [DONORS[i] for i in c] for c in classes.values() if len(c) > 1
            ]
        for i, j in combinations(range(39), 2):
            a, b = (first(m[i][h], m[j][h]) for h in (0, 1))
            if a is not None or b is not None:
                depth = min(x for x in (a, b) if x is not None)
                sid = dict(
                    seed=row["seed"],
                    reverse=row["reverse"],
                    origins=[DONORS[i], DONORS[j]],
                )
                if depth > latest[0]:
                    latest = depth, sid
                # Observer 0 already supplied 24 responses when 1 starts its block.
                need = 0 if a is not None else b
                if need > last_second[0]:
                    last_second = need, sid
    return dict(
        counts=counts,
        equalDepthLatest=latest,
        latestAt1GivenAll24At0=last_second,
        unresolved=sizes,
    )


def run():
    assert remote_length() == 294
    result = {}
    for block, folder in (("prior", "held"), ("fresh", "alternating")):
        cal = load(HERE.parent / folder / "calibration.json.gz")
        assert [(row["seed"], row["reverse"]) for row in cal["openings"]] == [
            (s, rev)
            for s in (range(5000, 5064) if block == "prior" else range(6000, 6016))
            for rev in (False, True)
        ]
        result[block] = statistics(
            (row, menu(cal, row, audit=True)) for row in cal["openings"]
        )
    alt = json.loads((HERE.parent / "alternating/readings.json").read_text())
    failed = next(
        r
        for r in alt["unresolvedAt24"]
        if r["mode"] == "directions" and r["reader"] == "pooled"
    )
    result["alternatingControl"] = failed
    result["selectedFreshSeeds"] = sorted(
        {failed["seed"], result["fresh"]["equalDepthLatest"][1]["seed"]}
    )
    result["remoteEntryCount"] = remote_length()
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    r = run()
    raw = json.dumps(r, sort_keys=True, indent=2) + "\n"
    path = HERE / "forecasts.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print(raw)
