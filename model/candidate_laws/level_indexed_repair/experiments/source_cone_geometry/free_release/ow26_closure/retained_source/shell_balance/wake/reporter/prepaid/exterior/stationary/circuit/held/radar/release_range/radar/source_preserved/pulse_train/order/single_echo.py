"""Could either source prepare the opposite clock-window nesting in a single paid echo?"""

from collections import Counter
from graphlib import TopologicalSorter
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parents[1] / "read.py"))
RADAR = SOURCE["OLD"]


def books(snapshot, chart, edge, formation):
    echo = snapshot["words"]
    joined = {
        h: formation.get(h, "") + echo.get(h, "")
        for h in formation.keys() | echo.keys()
    }
    # A ticket is a common event of its issuer and receiver. Nondecreasing
    # local order can only enforce a strict inequality if it enforces an order.
    journals, parents, _ = RADAR["ordered"](joined, chart)
    ancestors = {}
    for event in TopologicalSorter(parents).static_order():
        ancestors[event] = set().union(*(ancestors[p] | {p} for p in parents[event]))
    by_clock = []
    for h in edge:
        earlier = bytes.fromhex(formation.get(str(h), ""))
        base = snapshot["opening"][str(h)][0] - sum(w % 8 >= 3 for w in earlier)
        assert base >= 0
        receipts = [e for e in journals.get(h, ()) if e[1] == h]
        by_clock.append((base, receipts))
    return ancestors, by_clock


def count_windows(left, right, reset):
    clocks = []
    for _, pair in (left, right):
        clocks.append(
            [
                {i: t for i, t in enumerate(receipts, 1 if reset else base + 1)}
                for base, receipts in pair
            ]
        )
    h, t = [sorted(clocks[0][s].keys() & clocks[1][s].keys()) for s in range(2)]
    counts = Counter()
    for i, k in combinations(h, 2):
        for j, later in combinations(t, 2):
            counts["windows"] += 1
            counts["equal lengths"] += k - i == later - j
            inside = []
            for (ancestors, _), (caller, mirror) in zip(
                (left, right), clocks, strict=True
            ):
                inside.append(
                    (
                        caller[i] in ancestors[mirror[j]]
                        and mirror[later] in ancestors[caller[k]],
                        mirror[j] in ancestors[caller[i]]
                        and caller[k] in ancestors[mirror[later]],
                    )
                )
            counts["reversed"] += (inside[0][0] and inside[1][1]) or (
                inside[0][1] and inside[1][0]
            )
    return counts


def main():
    data = RADAR["load"](HERE.parents[1] / "books.json.gz")
    assert set(data) == {"14", "18"} and data["14"] == data["18"]
    panel = data["14"]
    arms = panel["trials"]
    chart, sites = panel["roster"], panel["sources"]
    eligible = Counter()
    totals = {}
    pairs = (("C3", "blank"), ("C3", "direct"), ("direct", "blank"))
    for i, edge in enumerate(panel["pairs"]):
        h, t = edge
        for k in range(len(SOURCE["DOSES"])):
            shots = {a: args["shots"][i][k] for a, args in arms.items()}
            observed = {
                a: RADAR["observe"](s, h, t, chart, sites, a if a != "direct" else "C3")
                for a, s in shots.items()
            }
            for a, b in pairs:
                if not SOURCE["accepted"](observed[a], observed[b]):
                    continue
                if any(
                    shots[arm]["words"].get(str(site))
                    for arm in (a, b)
                    for site in sites
                ):
                    continue
                if any(
                    SOURCE["price"](shots[arm]["bids"], sites, chart)
                    != (2, 2 if arm == "blank" else 1)
                    for arm in (a, b)
                ):
                    continue
                eligible[a, b] += 1
                for with_formation in (False, True):
                    runs = [
                        books(
                            shots[arm],
                            chart,
                            edge,
                            arms[arm]["formation"] if with_formation else {},
                        )
                        for arm in (a, b)
                    ]
                    for reset in (False, True):
                        key = (a, b, with_formation, reset)
                        totals.setdefault(key, Counter()).update(
                            count_windows(*runs, reset)
                        )
    for pair in pairs:
        direct = pair[0] == "direct"
        assert eligible[pair] == (152 if direct else 120)
        for extended in (False, True):
            all_windows, same_length = (
                (154, 83) if direct else (35, 25) if extended else (12, 10)
            )
            for reset in (False, True):
                assert totals[*pair, extended, reset] == {
                    "windows": all_windows,
                    "equal lengths": same_length,
                    "reversed": 0,
                }
            print(
                pair,
                "including formation" if extended else "echo only",
                eligible[pair],
                "eligible programmes;",
                all_windows,
                "windows,",
                same_length,
                "equal-length, 0 reversed.",
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
