"""Compare a Newtonian timing requirement with the signed probe events on both paths."""

from bisect import bisect_left
from pathlib import Path
from fractions import Fraction as F
from graphlib import TopologicalSorter
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "timed_circuit/read.py"))
load = LAB["load"]


def shot(chart, mode, occ, label, row, original):
    h = int(label.split("/")[0])
    b = row["timing"]
    _, ts, order = LAB["OPT"]["books"](b["prior"], b["words"], chart)
    drivers = set(b["drivers"])
    assert sorted(v % 10**6 for v in drivers) == [25, 788046, 788054, 788063]
    motors = {u for u in ts if u[0] in drivers}
    path = LAB["OPT"]["ordinary"](h, ts, motors)
    assert set(ts) == motors | {u for u, v in path}
    walk = LAB["PARENT"]["RAY"]["path"](h, original["flight"], chart)
    assert [h] + [v[0] for u, v in path] == walk
    for payer in drivers:
        for q in chart[str(payer)]["doors"]:
            assert sum(u[0] == payer and v[0] == q for u, v in ts.items()) == 19
    clocks = {}
    fixed = {}
    for sh, payer in b["clocks"].items():
        s = int(sh)
        clocks[s] = sorted(v for u, v in ts.items() if (u[0], v[0]) == (payer, s))
        assert len(clocks[s]) == 19
        fixed.update({v: (s, i) for i, v in enumerate(clocks[s], 1)})
    near = h == 15
    target = mode == "ring" and occ == "1"
    if target:
        nodes = (*path[-2], *path[-1])
        bins = [bisect_left(clocks[v[0]], v) for v in nodes]
        assert bins == ([8, 7, 8, 8] if near else [4, 4, 5, 5])
        for n, key in zip(nodes, ("P", "Y", "turn", "O"), strict=True):
            fixed[n] = ((near, key), 0)
    return order, fixed


def solve(books):
    # Uniform periods on every reported landmark. A given station's phase is shared
    # by all enrolled runs, including the opposite fork and the vacancy and bypass.
    edges = {}

    def add(i, j, delta):
        if (i, j) not in edges or edges[i, j] < delta:
            edges[i, j] = delta

    replays = []
    # Two weak limits set v=0 on opposite arms. The common strict interior
    # gives positive weight to every strict edge in their convex combinations.
    for zero in (None, True, False):
        eps = F(1, 4096) if zero is None else F(0)
        for order, anchors in books:
            fixed = {
                n: ((zero, *k) if isinstance(k, tuple) else k, date)
                for n, (k, date) in anchors.items()
            }
            replays.append((order, fixed, eps))
            past = {}
            for n in TopologicalSorter(order).static_order():
                prev = {}
                for p in order[n]:
                    for site, low in past[p].items():
                        if site not in prev or low + eps > prev[site]:
                            prev[site] = low + eps
                if n in fixed:
                    home, date = fixed[n]
                    for site, low in prev.items():
                        add(site, home, low - date)
                    prev = {home: date}
                past[n] = prev
        # Require equal total measurement interval on the two routes, as a strong test.
        for near in (True, False):
            add((zero, near, "P"), (zero, near, "O"), F(3, 4))
            add((zero, near, "O"), (zero, near, "P"), F(-3, 4))
            if zero is not None:
                if near == zero:
                    add((zero, near, "O"), (zero, near, "Y"), F(0))
                else:
                    add((zero, near, "Y"), (zero, near, "O"), F(1, 4))
    offsets = {k: F(0) for edge in edges for k in edge}
    for _ in offsets:
        for (i, j), w in edges.items():
            offsets[j] = max(offsets[j], offsets[i] + w)
    assert all(offsets[j] - offsets[i] >= w for (i, j), w in edges.items()), zero
    for order, fixed, eps in replays:
        dates = {}
        first = min(offsets[h] + date for h, date in fixed.values()) - 1
        for n in TopologicalSorter(order).static_order():
            low = max((dates[p] + eps for p in order[n]), default=first)
            if n in fixed:
                h, date = fixed[n]
                dates[n] = offsets[h] + date
                assert dates[n] >= low
            else:
                dates[n] = low
    return (
        {site % 10**6: date for site, date in offsets.items() if isinstance(site, int)},
        {
            zero: {
                near: offsets[zero, near, "O"] - offsets[zero, near, "Y"]
                for near in (False, True)
            }
            for zero in (None, True, False)
        },
    )


def main():
    panels = load(HERE / "clocked.json.gz")
    raw = load(HERE / "books96.json.gz")
    for width, panel in panels.items():
        tr = panel["trials"]
        books = []
        for mode, sources in tr.items():
            for occ, src in sources.items():
                for label, row in src["trials"].items():
                    h = label.split("/")[0]
                    prior = raw[width]["trials"][mode][occ]
                    assert row["next_service"] == prior["trials"][label]["next_service"]
                    assert src["pulse"] == prior["pulse"]
                    orig = prior["trials"][h + "/1"]
                    books.append(shot(panel["roster"], mode, occ, label, row, orig))
        phases, outgoing = solve(books)
        assert phases == {
            12: 0,
            788043: 0,
            788060: 0,
            788053: 0,
            788051: F(3, 4),
            788058: F(1, 1024),
        }
        midpoint = outgoing[None][True]
        assert midpoint == outgoing[None][False] == F(3071, 4096)
        total = F(3, 4)
        assert outgoing[True] == {True: 0, False: total}
        assert outgoing[False] == {True: total, False: 0}
        for ratio in (F(1), F(7, 4), F(173, 100), F(1764, 1000)):
            t = (ratio - 1) * midpoint / (total + (ratio - 1) * midpoint)
            near = (1 - t) * midpoint + t * total
            far = (1 - t) * midpoint
            assert 0 <= t < 1 and near * total / (far * total) == ratio
        print(
            width,
            "tested bins near 8/7/8/8, far 4/4/5/5. Sharp positive time-denominator ratio has no finite upper bound.",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
