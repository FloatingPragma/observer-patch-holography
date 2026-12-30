"""Predict two regional journals and two-way counts on their common cut."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parent / "forecast.py"))
R, REC, SITES = F["R"], F["REC"], F["SITES"]
INNER = (0, 7)
# Each entry is a direction of issue, paired with receipt across the interface.
EDGES = ((0, 33), (33, 0), (0, 65), (65, 0))
DRIVES = {"plus": (5, 17, 9, 1), "minus": (13, 1, 9, 17)}


def schedule(states, moves, weights):
    """Euler circuit with one exposure per (opening, payer) at each specified weight."""
    edges = defaultdict(list)
    for s in states:
        for u, w in reversed(tuple(zip(SITES, weights, strict=True))):
            edges[s].extend([(moves[s][u], u)] * w)
    stack = [(F["LAB"]["START"], None)]
    reverse = []
    while stack:
        s, _ = stack[-1]
        if edges[s]:
            stack.append(edges[s].pop())
        else:
            reverse.append(stack.pop())
    walk = reverse[::-1]
    assert walk[-1][0] == walk[0][0] and Counter(
        (s, u) for (s, _), (_, u) in zip(walk, walk[1:])
    ) == {(s, u): w for s in states for u, w in zip(SITES, weights, strict=True)}
    return [u for _, u in walk[1:]]


def empty_table():
    return {"inside": [0] * 9, "outside": [0] * 3, "crossings": [0] * 4}


def census(panel, book, cycles):
    moves, paths = R["transitions"](panel, book)
    states, _ = R["partition"](panel, moves)
    last = R["chronology"](panel, cycles, moves, paths, states)
    by_source = {d: {u: empty_table() for u in SITES} for d in (0, 1)}
    for s in states:
        for u in SITES:
            route = paths[s, u][0]
            home, door = route[-1]
            if home != 33:
                continue
            i, j, k, l = last[moves[s][u]]
            assert k == door
            row = by_source[door][u]
            row["inside"][3*i+j] += 1
            row["outside"][l] += 1
            for h, d in route:
                edge = (h, panel["doors"][str(h)][d])
                if edge in EDGES:
                    row["crossings"][EDGES.index(edge)] += 1
    return moves, states, by_source


def forecast():
    archives = [R["load"](p) for p in
                (REC.parents[2]/"books.json.gz", REC/"books.json.gz", REC/"cycles.json.gz")]
    reference = None
    for key in sorted(archives[0]):
        moves, states, by_source = census(*(a[key] for a in archives))
        assert reference is None or reference == by_source
        reference = by_source
        if key == "1477/0":
            plans = {name: schedule(states, moves, weights) for name, weights in DRIVES.items()}
    return {
        "sourceSurvey": reference,
        "runs": {
            name: {"payers": plans[name], "weights": weights, "marks": {
                d: {k: [sum(w*n for w, n in zip(weights, col, strict=True))
                        for col in zip(*(reference[d][u][k] for u in SITES), strict=True)]
                    for k in reference[d][0]} for d in (0, 1)}}
            for name, weights in DRIVES.items()
        },
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    data = forecast()
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True) + "\n"
    path = HERE / "forecast.json"
    if args.record:
        with path.open("x") as out:
            out.write(raw)
    assert raw == path.read_text()
    for name, p in data["runs"].items():
        print(name, len(p["payers"]), p["marks"][0])
