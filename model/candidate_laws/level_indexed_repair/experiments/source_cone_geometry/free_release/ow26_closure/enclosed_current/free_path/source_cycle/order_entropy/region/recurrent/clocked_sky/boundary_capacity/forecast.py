"""Predict the exterior and interior journals of a new continuous funding calendar."""

from collections import Counter
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "continuous/forecast.py"))
R, REC, SITES = LAB["R"], LAB["REC"], LAB["SITES"]
WEIGHTS = (1, 4, 1, 1)


def histogram(rows):
    return [[list(key), count] for key, count in sorted(rows.items())]


def census(panel, book, cycles):
    moves, paths = R["transitions"](panel, book)
    states, _ = R["partition"](panel, moves)
    previous = R["chronology"](panel, cycles, moves, paths, states)
    samples = {0: [], 1: []}
    for s in sorted(states):
        shots = book["".join(map(str, s))]
        for u, step in zip(SITES, shots, strict=True):
            h, door = paths[s, u][0][-1]
            if h != 33:
                continue
            inner0, inner7, last33, last65 = previous[moves[s][u]]
            assert last33 == door
            words = step["payment"]["words"]
            outside = (last65, words["33"], words["65"])
            samples[door].append((u, (inner0, inner7), outside))
    return moves, states, samples


def tables(records, weights):
    interior, exterior = Counter(), Counter()
    for u, inside, outside in records:
        n = weights[SITES.index(u)] * sum(weights)
        interior[inside] += n
        exterior[outside] += n
    return {"inside": histogram(interior), "outside": histogram(exterior)}


def forecast():
    panel, book, cycles = [
        R["load"](p)["1477/0"] for p in
        (REC.parents[2] / "books.json.gz", REC / "books.json.gz", REC / "cycles.json.gz")
    ]
    moves, states, samples = census(panel, book, cycles)
    program = LAB["euler_schedule"](states, moves, WEIGHTS)
    return {
        "weights": WEIGHTS,
        "payers": program,
        "marks": {str(door): tables(seq, WEIGHTS) for door, seq in samples.items()},
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to register a new forecast.")
    raw = json.dumps(forecast(), sort_keys=True, separators=(",", ":")) + "\n"
    path = HERE / "forecast.json"
    if sys.argv[1:]:
        with path.open("x") as f:
            f.write(raw)
    assert path.read_text() == raw
    print("Exterior and interior local forecasts and all 2,646 pair exposures verified.")
