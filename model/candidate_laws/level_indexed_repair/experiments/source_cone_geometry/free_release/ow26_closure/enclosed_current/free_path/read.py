"""Follow the one mobile grant on the held books; compare the frozen predictions."""

from collections import Counter, defaultdict, deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "predict.py"))
possibilities = run_path(str(HERE / "ordering.py"))["possibilities"]
load = P["load_file"]


def recorded_route(start, pages, roster, sink):
    books = {int(u): deque(bytes.fromhex(tape)) for u, tape in pages.items()}
    path = [start]
    while path[-1] != sink and books.get(path[-1]):
        u = path[-1]
        outgoing = books[u].popleft()
        assert outgoing < 3
        v = roster[u][0][outgoing]
        path.append(v)
        if v != sink:
            incoming = books[v].popleft()
            assert 3 <= incoming < 6 and roster[v][1][incoming - 3] == u
    assert all(not remainder for remainder in books.values())
    edges, _ = P["tickets"](pages, roster, sink)
    assert edges == Counter(zip(path, path[1:]))
    return path, edges


def ranges(source, contacts, sink):
    # BFS on an independently archived expansion of the actual mesh, stopped at
    # the first incomplete layer. Every returned distance has a shortest-path certificate.
    depth = {source: 0}
    layer = {source}
    while layer and layer <= contacts.keys():
        near = {v for u in layer for v in contacts[u]} - depth.keys() - {sink}
        next_depth = depth[next(iter(layer))] + 1
        depth.update({v: next_depth for v in near})
        layer = near
    return depth


def sign(value):
    return int(value > 0) - int(value < 0)


def read():
    training = load(HERE / "training.json.gz")
    offices = load(HERE.parent / "books.json.gz")
    chart = load(HERE / "contacts.json.gz")
    held = load(HERE / "held.json.gz")
    forecasts = load(HERE / "forecasts.json.gz")
    assert held.keys() == training.keys() == forecasts.keys() == chart.keys()
    stats, shells, per_level = Counter(), Counter(), defaultdict(Counter)
    exit_payers = Counter()
    signs, first_signs = defaultdict(set), defaultdict(set)
    examples = {}
    for key, panel in training.items():
        level = int(key.split("/")[0])
        roster = {int(u): row for u, row in panel["roster"].items()}
        sink = offices[key]["sink"]
        contacts = {int(u): doors for u, doors in chart[key].items()}
        radii = {s: ranges(s, contacts, sink) for s in panel["sources"]}
        assert held[key].keys() == forecasts[key].keys() == panel["trials"].keys()
        for label, (first, _) in panel["trials"].items():
            s, dose, buyer = map(int, label.split("/"))
            path, edges = recorded_route(buyer, held[key][label], roster, sink)
            blank, _ = recorded_route(buyer, first, roster, sink)
            guess = forecasts[key][label]
            assert guess["source_only_and_reverse"] == path
            firsts, unique = possibilities(edges, roster, buyer, path[-1])
            assert path[1] in firsts
            depth = radii[s]
            step = depth[path[1]] - depth[buyer]
            # Retaining the identities of the opening as well as the total and
            # launch contact range makes within-group disagreements stricter.
            first_signs[key, dose, depth[buyer]].add(sign(step))
            if sink not in (path[-1], blank[-1]):
                direction = sign(depth[path[-1]] - depth[blank[-1]])
                signs[key, dose, depth[buyer]].add(direction)
                shells[direction] += 1
                per_level[level][direction] += 1
            else:
                last = path[-2] if path[-1] == sink else path[-1]
                old = blank[-2] if blank[-1] == sink else blank[-1]
                exit_payers[sign(depth[last] - depth[old])] += 1
            flags = dict(
                matches=True,
                exit_held=path[-1] == sink,
                exit_blank=blank[-1] == sink,
                changed=path != blank,
                first_changed=path[1] != blank[1],
                landing_changed=path[-1] != blank[-1],
                revisits_changed=len(path) - len(set(path))
                != len(blank) - len(set(blank)),
                avoids_source=s not in path and s not in blank,
                changed_avoiding_source=path != blank
                and s not in path
                and s not in blank,
                prices_only_wrong=path != guess["prices_only"],
                doors_only_wrong=path != guess["doors_only"],
                both_controls_wrong=path != guess["doors_only"]
                and path != guess["prices_only"],
                ambiguous_first=len(firsts) > 1,
                ambiguous_route=not unique,
            )
            stats.update({k: int(v) for k, v in flags.items()})
            stats["transfers"] += len(path) - 1
            for feature in (
                "ambiguous_first",
                "ambiguous_route",
                "both_controls_wrong",
            ):
                if flags[feature] and feature not in examples:
                    examples[feature] = (
                        key,
                        label,
                        firsts,
                        path[1],
                        path[-1],
                        len(path) - 1,
                    )
    print("192 individual comparisons", dict(stats))
    print(
        "Change in landing shell relative to blank (in, equal, out)",
        dict(sorted(shells.items())),
    )
    print(
        "Per level, in / equal / out",
        {k: [v[x] for x in (-1, 0, 1)] for k, v in per_level.items()},
    )
    print(
        "Last working contacts for comparisons involving a collector:",
        dict(exit_payers),
    )
    for title, groups in (("landing shift", signs), ("initial direction", first_signs)):
        print(
            title,
            "at fixed opening, dose and launch shell:",
            len(groups),
            "classes,",
            sum(len(v) > 1 for v in groups.values()),
            "mixed,",
            sum({-1, 1} <= v for v in groups.values()),
            "with both signs.",
        )
    print(
        "Example (panel, source/dose/buyer, possible first doors, observed first, end, transfers)",
        examples,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    read()
