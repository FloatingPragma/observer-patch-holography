"""Test the complete interior's entropy price from the observations on its rim."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
POOLED = run_path(str(HERE / "pooled.py"))
P = run_path(str(HERE.parent / "read.py"))
R = P["R"]
load = R["load"]
CUT = R["CUT"]
KEYS = R["KEYS"]
TRAIN = P["PRE"]["SEEDS"]
HELD = tuple(i for i in range(1510, 1526) if i not in TRAIN)
DIRECTIONS = tuple(R["SIGNS"][R["HIGH"].index(m)] for m in P["MASKS"])


def report(data, homes):
    return tuple((h, data[h]) for h in homes if h in data)


def receipts(pair):
    ans = []
    for stage in pair:
        readings = []
        for h, s in stage:
            slots = bytes(w & 7 for w in s if (w & 7) >= 3)
            if slots:
                readings.append((h, slots))
        ans.append(tuple(readings))
    return tuple(ans)


def count_choices(records, funders):
    table = defaultdict(set)
    for key, u in zip(records, funders, strict=True):
        table[key].add(u)
    return tuple(len(table[key]) for key in records)


def derivatives(sizes):
    # Exponential of 640 times each registered derivative.
    assert len(sizes) == 640
    rows = [prod(sizes[k : k + 40]) for k in range(0, 640, 40)]
    return tuple(
        prod(F(q) ** -e for e, q in zip(s, rows, strict=True)) for s in DIRECTIONS
    )


def evaluate(full, detectors, starts):
    forecasts = [count_choices(rows, starts) for rows in detectors]
    sizes = Counter(full)
    actual = tuple(sizes[x] for x in full)
    measured = derivatives(actual)
    scores = []
    for proposed in forecasts:
        wrong = sum(x != y for x, y in zip(proposed, actual, strict=True))
        erroneous = sum(
            x != y for x, y in zip(derivatives(proposed), measured, strict=True)
        )
        scores.append((wrong, erroneous))
    return scores, len(sizes), len(set(detectors[0]))


def census(seed, books, sources, prior, geo):
    sites = {int(h): v for h, v in geo["sites"].items()}
    sink = geo["sink"]
    cuts = list(run_path(str(CUT / "shared/measure.py"))["rims"](sites, sink))
    groups = [
        (sorted(cuts[k][0]), sorted({a for a, _ in cuts[k][1]})) for k in (6, 7, 8)
    ]
    starts = sorted({b for _, b in cuts[8][1]})
    assert len(starts) == 40 and set(books) == set(KEYS)
    contours = [cuts[i][0] for i in (6, 7, 8)]
    by_cut = [([], [[], [], [], []]) for _ in groups]
    assert set(map(int, prior)) == set(sites)
    assert sites[32]["priority"][2] == 17
    assert all(set(POOLED["BUYERS"]) | {32} <= region for region in contours)
    pooled = {len(region): [] for region in contours}
    total = 0
    for j, key in enumerate(KEYS):
        src = sources[key]["source"]
        R["prior"]["audit_source"](key, src, sites, sink)
        source = {int(h): bytes.fromhex(s) for h, s in src.items()}
        last = {int(h): int(t, 16) for h, t in prior.items()}
        for h, seq in source.items():
            for w in seq:
                if (w & 7) < 3:
                    assert (w & 7) == ((last[h] & 7) + 1) % 3
                    last[h] = w
                else:
                    last[h] |= w & 248
        assert sorted(map(int, books[key])) == starts
        for u in starts:
            added = books[key][str(u)]
            after = {int(h): bytes.fromhex(w) for h, w in added.items()}
            path = R["R"]["trace"](added, u, sites, sink)
            total += len(path)
            # Validate every step and payload on the one free surplus.
            state = last.copy()
            for a, b, w in path:
                assert w == (state[a] & 248) + ((state[a] & 7) + 1) % 3
                state[a] = w
                if b != sink:
                    state[b] |= w & 248
            for (interior, rim), inside, (full, detectors) in zip(
                groups, contours, by_cut, strict=True
            ):
                full.append((report(source, interior), report(after, interior)))
                pooled[len(interior)].append(
                    POOLED["survey"](source, after, rim, inside == contours[1])
                )
                pair = (report(source, rim), report(after, rim))
                first = next(((a, b) for a, b, _ in path if b in inside), None)
                detectors[0].append(pair)
                detectors[1].append(receipts(pair))
                detectors[2].append(pair[1])
                detectors[3].append((j, first))
    result = []
    for k, ((interior, _), (full, detectors)) in enumerate(
        zip(groups, by_cut, strict=True), 6
    ):
        classes = POOLED["audit"](
            seed, k, full, detectors, pooled[len(interior)], starts, KEYS
        )
        scores, n, rims = evaluate(full, detectors, starts * 16)
        assert classes[0] == n
        result.append((scores, n, rims, classes[1:]))
    return total, result


def run(seeds):
    geo = load(CUT / "books-202-1500.json.gz")
    sources = load(R["FRESH"] / "books.json.gz")
    held = load(HERE / "held.json.gz") if set(seeds).intersection(HELD) else None
    trained = (
        load(HERE.parent / "all.json.gz") if set(seeds).intersection(TRAIN) else None
    )
    if held:
        assert set(held["books"]) == set(held["prior"]) == set(map(str, HELD))
    for seed in seeds:
        if seed in TRAIN:
            books = trained[str(seed)]
            prior = load(HERE.parents[1] / f"prior-{seed}.json.gz")
        else:
            books = held["books"][str(seed)]
            prior = held["prior"][str(seed)]
        n, res = census(seed, books, sources[str(seed)]["arms"], prior, geo)
        print(seed, n, res, flush=True)
        yield seed, n, res


def check(record=False):
    import json

    rows = list(run(range(1510, 1526)))
    data = json.dumps(rows, indent=2) + "\n"
    path = HERE / "results.json"
    if record:
        path.write_text(data)
    assert path.read_text() == data
    for group in (TRAIN, HELD):
        trials = [(n, cuts) for seed, n, cuts in rows if seed in group]
        print(len(trials), sum(n for n, _ in trials), "transfers")
        for detector in range(4):
            print(
                detector,
                [
                    [sum(cuts[k][0][detector][j] for _, cuts in trials) for j in (0, 1)]
                    for k in range(3)
                ],
            )


if __name__ == "__main__":
    from argparse import ArgumentParser

    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    check(parser.parse_args().record)
