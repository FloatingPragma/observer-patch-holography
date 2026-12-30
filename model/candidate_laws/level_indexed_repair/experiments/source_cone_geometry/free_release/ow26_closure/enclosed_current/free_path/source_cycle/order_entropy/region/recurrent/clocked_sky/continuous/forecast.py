"""Freeze a continuous funding schedule and the numbered terminal-marker predictions."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
REC = HERE.parents[1]
R = run_path(str(REC / "read.py"))
SITES = (0, 7, 33, 65)
OUTLETS = ((7, 0), (7, 1), (33, 0), (33, 1), (65, 1), (65, 2))
START = (0, 0, 0, 0)
WARM = (7, 7, 33, 33, 65, 65)
MIXES = {"equal": (1, 1, 1, 1), "centre": (2, 1, 1, 1)}


def euler_schedule(states, moves, weights):
    """Walk every specified purchase and successor pair at its exact multiplicity."""
    desired = {
        ((s, u), (moves[s][u], v)): wu * wv
        for s in states
        for u, wu in zip(SITES, weights, strict=True)
        for v, wv in zip(SITES, weights, strict=True)
    }
    neighbours = defaultdict(list)
    for (a, b), count in sorted(desired.items(), reverse=True):
        neighbours[a].extend([b] * count)
    start = (START, 0)
    stack, reverse_walk = [start], []
    while stack:
        vertex = stack[-1]
        if neighbours[vertex]:
            stack.append(neighbours[vertex].pop())
        else:
            reverse_walk.append(stack.pop())
    walk = list(reversed(reverse_walk))
    assert walk[0] == walk[-1] == start and Counter(zip(walk, walk[1:])) == desired
    return [u for _, u in walk]


def empty_marker():
    return {
        "outlets": [[0] * 6 for _ in SITES],
        "lastDoors": [[0] * 3 for _ in range(3)],
    }


def add_marker(row, last, v, terminal, count):
    row["outlets"][SITES.index(v)][OUTLETS.index(terminal)] += count
    row["lastDoors"][last[0]][last[1]] += count


def forecast():
    panels = R["load"](REC.parents[2] / "books.json.gz")
    measured = R["load"](REC / "books.json.gz")
    cycles = R["load"](REC / "cycles.json.gz")
    panel = panels["1477/0"]
    moves, paths = R["transitions"](panel, measured["1477/0"])
    recurrent, _ = R["partition"](panel, moves)
    previous_doors = R["chronology"](panel, cycles["1477/0"], moves, paths, recurrent)
    data = {}
    for name, weights in MIXES.items():
        marks = {str(d): empty_marker() for d in (0, 1)}
        for s, (i, u), (j, v) in product(recurrent, enumerate(SITES), enumerate(SITES)):
            endpoint = paths[s, u][0][-1]
            if endpoint[0] != 33:
                continue
            next_state = moves[s][u]
            arrival = paths[next_state, v][0][-1]
            add_marker(
                marks[str(endpoint[1])],
                previous_doors[next_state],
                v,
                arrival,
                weights[i] * weights[j],
            )
        data[name] = {
            "weights": list(weights),
            "payers": euler_schedule(recurrent, moves, weights),
            "marks": marks,
        }
    return data


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    draft = json.dumps(forecast(), sort_keys=True, separators=(",", ":")) + "\n"
    path = HERE / "forecast.json"
    if args.record:
        with path.open("x") as f:
            f.write(draft)
    assert path.read_text() == draft
    print("Complete donor schedules and both local outlet-clock forecasts reproduced.")
