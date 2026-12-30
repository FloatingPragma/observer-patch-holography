"""Read the first divergent payees after a shared incoming transfer."""

from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FREE = HERE.parent
FLIGHT = run_path(str(FREE / "read.py"))
ROUTES = run_path(str(FREE / "work_range/bundles/routes.py"))
load = FLIGHT["load"]
BUDGET = 384
# Opening, dose, launcher and two sources map to their common ingress, payees and signs.
CASES = {
    ("202/1477", 96, 9, 0, 5): ((9, 18, 7, 35), (1, -1)),
    ("202/1477", 96, 9, 0, 7): ((9, 18, 7, 35), (-1, 1)),
    ("202/1477", 96, 2, 3, 7): ((2, 9, 20, 18), (1, -1)),
    ("2/2026", 24, 12, 7, 65): ((12, 25, 30, 2), (-1, 1)),
    ("3/2026", 24, 12, 7, 257): ((12, 25, 30, 2), (-1, 1)),
}


def flights():
    training = load(FREE / "training.json.gz")
    held = load(FREE / "held.json.gz")
    forecasts = load(FREE / "forecasts.json.gz")
    offices = load(FREE.parent / "books.json.gz")
    others = load(FREE.parent / "projected/neighbours.json.gz")
    panels = ROUTES["geometry"]()["levels"]
    result = {}
    for key, journal in held.items():
        panel = panels[key.split("/")[0]]
        doors, depth = ROUTES["doors_and_depth"](panel)
        roster = {int(u): v for u, v in training[key]["roster"].items()}
        assert all(doors[u] == row[0] for u, row in roster.items())
        sink = panel["sink"]
        sources = set()
        for label, receipts in journal.items():
            s, q, buyer = map(int, label.split("/"))
            path, _ = FLIGHT["recorded_route"](buyer, receipts, roster, sink)
            assert path == forecasts[key][label]["source_only_and_reverse"]
            result[key, q, buyer, s] = path
            sources.add((s, q))
        for s, q in sources:
            book = FLIGHT["P"]["source_pages"](offices[key], others[key], s, q)
            transfers, _ = FLIGHT["P"]["tickets"](book, roster, sink)
            for radius in (2, 3, 4, 5):
                assert depth[s] < radius
                flux = sum(
                    n * (int(depth.get(v, radius) >= radius) - int(depth[u] >= radius))
                    for (u, v), n in transfers.items()
                )
                assert flux == q
    assert len(result) == 192
    return result, panels


def first_forks():
    paths, panels = flights()
    groups = defaultdict(dict)
    for (key, q, buyer, source), path in paths.items():
        groups[key, q, buyer][source] = path
    forks = {}
    omitted = Counter()
    for tag, arms in groups.items():
        key, q, buyer = tag
        level = key.split("/")[0]
        sink = panels[level]["sink"]
        for s, t in combinations(sorted(arms), 2):
            x, y = arms[s], arms[t]
            i = next((i for i, (u, v) in enumerate(zip(x, y)) if u != v), None)
            if i is None or i < 2:
                omitted[level, "no working fork after common ingress"] += 1
                continue
            a, j, u = x[i - 2 : i + 1]
            v = y[i]
            if sink in (u, v) or s in (a, j) or t in (a, j):
                omitted[level, "collector or source on ingress"] += 1
                continue
            assert x[:i] == y[:i] and u != v
            forks[key, q, buyer, s, t] = (a, j, u, v)
    assert len(forks) + omitted.total() == 288
    for case, (points, _) in CASES.items():
        assert forks[case] == points
    light = paths["202/1477", 96, 9, 5]
    assert light[:3] == [9, 18, 35] and light[14] == 7 and 5 not in light
    assert paths["3/2026", 24, 12, 7][-1] == paths["3/2026", 24, 12, 257][-1] == 267
    return forks, omitted, panels


def purchases():
    needs = defaultdict(lambda: defaultdict(set))
    for (key, q, _, s, t), (points, _) in CASES.items():
        for arm in ("blank", f"{s}/{q}", f"{t}/{q}"):
            needs[key][arm].update((s, t, *points))
    return needs
