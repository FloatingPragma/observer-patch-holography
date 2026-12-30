"""Compare pre-registered honeycomb work lengths with the sixth buyer's receipts."""

import argparse
from collections import defaultdict
from itertools import combinations
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE.parent / "clock.py"))
RULER = run_path(str(HERE.parent / "ruler.py"))
LENGTH = run_path(str(HERE / "forecast.py"))["length"]
NAMES = ("Y", "F", "O", "P", "K")
TARGET = (
    0.999877922236,
    0.816446744410,
    1.109101384434,
    1.049920125576,
    1.143346382725,
)


def frame():
    edges = set()
    stations = set()
    for _, homes, _, signed, _ in CLOCK["trials"]():
        stations.add(homes)
        edges.update(tuple(sorted((a[0], b[0]))) for a, b in signed.items())
    (homes,) = stations
    positions = CLOCK["REALIZE"](edges, homes[:4])
    (w,) = (h for h in positions if h % 10**6 == 788049)
    assert tuple(sorted((homes[1], w))) in edges and tuple(sorted((8, w))) in edges
    assert positions[w] == (1, -1, 0)
    estimates = [LENGTH(positions[w], positions[h]) for h in homes]
    assert all(abs(a - b) < 1e-12 for a, b in zip(estimates, TARGET, strict=True))
    straight = [sqrt(CLOCK["squared"](positions[w], positions[h])) for h in homes]
    cells = 64**2
    assert abs(estimates[1] ** 2 - (2 * cells - 1) / (3 * cells)) < 1e-12
    assert abs(estimates[0] ** 2 - (1 - 1 / cells)) < 1e-12
    previous_lengths = {
        round(LENGTH(positions[a], positions[b]), 8) for a, b in combinations(homes, 2)
    }
    assert [
        i for i, r in enumerate(estimates) if round(r, 8) not in previous_lengths
    ] == [4]
    return list(homes), w, estimates, straight


def collect():
    homes, w, estimates, straight = frame()
    base = RULER["load"](HERE.parents[3] / "books.json.gz")["14"]
    original = RULER["load"](HERE.parent / "five-21.json.gz")
    held = RULER["load"](HERE / "six-21.json.gz")
    assert original.keys() == held.keys() and len(held) == 32
    out = []
    for key, row in held.items():
        prev = original[key]
        assert prev["members"] == homes and row["members"] == homes + [w]
        assert prev["cut"] == row["cut"] and prev["issue"] == row["issue"]
        for f in ("local", "blank"):
            assert all(row[f][h] == words for h, words in prev[f].items())
        for dose, cols in prev["columns"].items():
            for buyer, logs in cols.items():
                assert all(
                    row["columns"][dose][buyer][h] == ws for h, ws in logs.items()
                )
        calibrate = RULER["B"]["calibrate"]
        old = calibrate(prev, homes, base["roster"])
        new = calibrate(row, homes + [w], base["roster"])
        for n, table in new.items():
            assert all(table[a, b] == old[n][a, b] for a, b in combinations(homes, 2))
            for peer, h, pred, ctrl in zip(
                NAMES, homes, estimates, straight, strict=True
            ):
                sq = table[w, h]
                observed = sqrt(sq)
                out.append(
                    (
                        key,
                        n,
                        peer,
                        sq,
                        observed,
                        pred,
                        observed / pred - 1,
                        ctrl,
                        observed / ctrl - 1,
                    )
                )
    assert len(out) == 320
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--all",
        action="store_true",
        help="Show each exact squared measurement and both predictions.",
    )
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    results = collect()
    by_peer = defaultdict(list)
    for row in results:
        key, n, peer, sq, obs, pred, rel, ctrl, err = row
        by_peer[peer].append(row)
        if args.all or abs(rel) > 0.025:
            print(
                f"{key} {n} W-{peer} squared={sq} measured={obs:.9f} prediction={pred:.9f} error={rel:+.4%} straight={ctrl:.9f} straight_error={err:+.4%}"
            )
    for peer, group in by_peer.items():
        lo = min(g[4] for g in group)
        hi = max(g[4] for g in group)
        worst = max(group, key=lambda g: abs(g[6]))
        ok = sum(abs(g[6]) <= 0.025 for g in group)
        controls = sum(abs(g[8]) <= 0.025 for g in group)
        print(
            f"{peer}: [{lo:.9f}, {hi:.9f}]; worst {worst[6]:+.4%} at {worst[0]} dose {worst[1]}; pass {ok}/{len(group)}; straight {controls}/{len(group)}"
        )


if __name__ == "__main__":
    main()
