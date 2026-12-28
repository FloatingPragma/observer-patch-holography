"""Choose remote launch homes on two openings and hold that choice on three more."""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
deps = run_path(str(HERE / "forecast.py"))
read, get_source = deps["read"], deps["get_source"]


def panel(archive, openings):
    table = {}
    for seed in openings:
        source = get_source(seed)
        cold = {int(h): s for h, s in source["sites"].items()}
        (sink,) = {v for s in cold.values() for v in s["near"] if v not in cold}
        cuts = list(read["rims"](cold, sink))[:9]
        outside_donors = sorted(cuts[8][0] - cuts[7][0])[:4]
        allowed = sorted(cuts[8][0] - set(outside_donors) - {0, 2, 4, 6})
        for m in range(16):
            paired = []
            for mode in ("balanced", "opposed"):
                tape = read["book"](
                    archive[f"{seed}/{m}/{mode}/during"]["tapes"]["early"]
                )
                paired.append(
                    Counter(
                        {h: sum((v & 7) < 3 for v in tape.get(h, b"")) for h in allowed}
                    )
                )
            table[seed, m] = {h: (paired[1][h] - paired[0][h]) % 3 for h in allowed}
    return table


def choose(table):
    homes = sorted(next(iter(table.values())))
    seeds = sorted({s for s, m in table})
    covered = {
        h: sum(1 << i for i, row in enumerate(table.values()) if row[h]) for h in homes
    }
    goal = 0
    for mask in covered.values():
        goal |= mask
    best = max(
        homes,
        key=lambda h: (
            min(sum(bool(table[s, m][h]) for m in range(16)) for s in seeds),
            -h,
        ),
    )
    # Keep the smallest representative of each training signature.
    reps = {}
    for h in homes:
        if covered[h]:
            reps.setdefault(covered[h], h)
    signature = list(reps.items())
    solution = None
    for size in range(1, len(signature) + 1):
        for subset in combinations(signature, size):
            mask = 0
            for m, h in subset:
                mask |= m
            if mask == goal:
                solution = [h for _, h in subset]
                break
        if solution is not None:
            break
    return best, solution


def evaluate(table, homes):
    seeds = sorted({s for s, _ in table})
    return {
        str(s): [m for m in range(16) if any(table[s, m][h] for h in homes)]
        for s in seeds
    }


def check():
    train = panel(read["load"](HERE / "books.json.gz"), (1501, 1502))
    best, selected = choose(train)
    held = panel(read["load"](HERE / "held-books.json.gz"), (1499, 1500, 1503))
    combined = {**train, **held}
    return dict(
        bestHome=best,
        cover=selected,
        bestChanges=evaluate(combined, [best]),
        coverChanges=evaluate(combined, selected),
        allRemoteChanges=evaluate(combined, sorted(next(iter(train.values())))),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(check(), indent=2) + "\n"
    dest = HERE / "remote-forecast.json"
    if args.record:
        dest.write_text(raw)
    assert raw == dest.read_text()
    print(
        "Remote launch choice and unopened comparisons verified on the source prefix."
    )
