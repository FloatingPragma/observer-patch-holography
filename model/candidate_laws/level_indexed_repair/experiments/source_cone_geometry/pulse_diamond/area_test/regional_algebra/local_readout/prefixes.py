"""Minimum positive fixed-prefix evidence for a frozen regional classification."""

import argparse
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
REGION = HERE.parent
PULSE = REGION.parents[1]
sys.path.insert(0, str(PULSE))
from read import MASKS, MATERIAL, book, load  # noqa: E402

SOURCES = {0, 3, 2, 9, 4, 13, 6, 1}
CLASSES = ((2, 3), (6,), (7,), (10,), (11,), (14,), (15,))
PAIRS = [p for p in combinations(MASKS, 2) if p != (2, 3)]
TARGET = (1 << len(PAIRS)) - 1


def books(seed=1501):
    archive = load(MATERIAL / f"paired-{seed}.json.gz")
    return {
        m: {
            h: bytes(w & 7 for w in row)
            for h, row in book(archive[str(m)]["11+10"]).items()
        }
        for m in MASKS
    }


def local_options(rows, homes):
    options = {}
    for h in homes:
        words = {m: rows[m].get(h, b"") for m in MASKS}
        cap = min(map(len, words.values()))
        # One bit per pair of *different* target classes. Later entries
        # matter only when at least one previously hidden pair separates.
        thresholds = {}
        for i, (a, b) in enumerate(PAIRS):
            k = next((j + 1 for j in range(cap) if words[a][j] != words[b][j]), None)
            if k:
                thresholds[k] = thresholds.get(k, 0) | (1 << i)
        covered = 0
        opts = []
        for k, extra in sorted(thresholds.items()):
            covered |= extra
            opts.append((k, covered))
        if opts:
            options[h] = opts
    return options


def solve(options):
    # Future reporters cannot remove an acquired distinction. Dynamic
    # programming keeps the cheapest prefix set for each achieved union.
    best = {0: (0, 0, ())}
    for h, opts in options.items():
        previous = dict(best)
        for seen, (size, cost, members) in previous.items():
            for k, addition in opts:
                cover = seen | addition
                if cover == seen:
                    continue
                candidate = (size + 1, cost + k, members + ((h, k),))
                if cover not in best or candidate < best[cover]:
                    best[cover] = candidate
    whole = 0
    for _, opts in options.items():
        whole |= opts[-1][1]
    return best[whole], [p for i, p in enumerate(PAIRS) if not (whole & (1 << i))]


def run():
    expected = json.loads((REGION / "classes.json").read_text())["1501/8"][
        "fundingClasses"
    ]["records"]
    assert expected == [list(c) for c in CLASSES]
    rows = books()
    homes = sorted(set.union(*(set(r) for r in rows.values())))
    opts = local_options(rows, homes)
    groups = {
        "regionalTrio": {h: opts[h] for h in (1, 82, 434) if h in opts},
        "allHomes": opts,
        "outsideSources": {h: opt for h, opt in opts.items() if h not in SOURCES},
    }
    out = {}
    for name, options in groups.items():
        (size, cost, members), misses = solve(options)
        out[name] = {
            "size": size,
            "totalEntries": cost,
            "reporters": members,
            "indistinguishablePairs": misses,
        }
    eligible = [
        o
        for o in ("allHomes", "outsideSources")
        if not out[o]["indistinguishablePairs"]
    ]
    if eligible:
        choice = min(eligible, key=lambda n: (out[n]["size"], n != "outsideSources"))
    else:
        choice = "allHomes"
    reporters = out[choice]["reporters"]
    readings = {m: [rows[m][h][:k].hex() for h, k in reporters] for m in MASKS}
    assert len({tuple(r) for r in readings.values()}) == 8
    control = books(1500)
    other = {m: [control[m][h][:k].hex() for h, k in reporters] for m in MASKS}
    assert set(tuple(r) for r in other.values()) == {("03", "040205")}
    assert all(r not in readings.values() for r in other.values())
    return {
        "groups": out,
        "selection": choice,
        "readings": readings,
        "opening1500Control": {
            "masks": MASKS,
            "commonReading": other[MASKS[0]],
            "lookupMatch": False,
        },
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    text = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    dest = HERE / "prefixes.json"
    if args.record:
        dest.write_text(text)
    else:
        assert text == dest.read_text()
