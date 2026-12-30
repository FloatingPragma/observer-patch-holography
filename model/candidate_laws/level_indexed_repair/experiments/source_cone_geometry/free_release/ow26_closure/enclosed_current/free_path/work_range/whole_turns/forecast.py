"""Exact finite-price and source forecasts from the independently recorded door roster."""

from fractions import Fraction
from functools import reduce
import gzip
from itertools import combinations
import json
from math import lcm
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SITES = HERE.parents[1] / "retained_grant/calibration.json.gz"


def solve(matrix, rhs):
    rows = [[Fraction(t) for t in (*row, b)] for row, b in zip(matrix, rhs, strict=True)]
    for i in range(len(rows)):
        pivot = next((j for j in range(i, len(rows)) if rows[j][i]), None)
        if pivot is None:
            raise ValueError("singular system")
        rows[i], rows[pivot] = rows[pivot], rows[i]
        scale = rows[i][i]
        rows[i] = [a / scale for a in rows[i]]
        for j, row in enumerate(rows):
            if i != j and row[i]:
                rows[j] = [x - row[i] * y for x, y in zip(row, rows[i], strict=True)]
    return [row[-1] for row in rows]


def prediction(panel, trim):
    raw = {int(k): v[0] for k, v in panel["roster"].items()}
    core = [0, *sorted(raw[0])]
    rim = sorted({v for u in core for v in raw[u]} - set(core))
    if trim:
        rim.pop()
    sites = core + rim
    doors = [[v if v in sites else -1 for v in raw[u]] for u in sites]
    lap = [[3 * (i == j) - doors[i].count(v) for j, v in enumerate(sites)]
           for i in range(len(sites))]
    cols = [solve(lap, [int(u == s) for u in sites]) for s in core]
    period = reduce(lcm, (x.denominator for col in cols for x in col))
    # In the exterior, leakage counts from these three homes independently identify
    # the three neighbour-source combinations, including their total.
    witnesses = None
    for trial in combinations(range(4, len(sites)), 3):
        minor = [[cols[k][i] for k in (1, 2, 3)] for i in trial]
        try:
            solve(minor, [1, 0, 0])
        except ValueError:
            continue
        witnesses = [sites[i] for i in trial]
        break
    assert witnesses is not None
    programs = {
        "central": [3, 0, 0, 0], "surround": [0, 1, 1, 1],
        "mixed": [2, 3, 1, 2], "blank": [0, 0, 0, 0],
    }
    for i in range(4):
        programs[f"meter{i}"] = [int(j == i) for j in range(4)]
    predicted = {}
    for name, weights in programs.items():
        turns = [period * sum(n * col[i] for n, col in zip(weights, cols, strict=True))
                 for i in range(len(sites))]
        assert all(x.denominator == 1 for x in turns)
        predicted[name] = {"dose": [period * a for a in weights], "turns": list(map(int, turns))}
    return {"sites": sites, "doors": doors, "witnesses": witnesses, "period": period,
            "runs": predicted}


def main():
    archive = json.loads(gzip.decompress(SITES.read_bytes()))
    panels = {}
    for level in (2, 3, 202):
        for aperture in ("full", "trim"):
            panel = prediction(archive[f"{level}/1477"], aperture == "trim")
            assert prediction(archive[f"{level}/2026"], aperture == "trim") == panel
            panels[f"{level}/{aperture}"] = panel
    raw = json.dumps(panels, indent=1) + "\n"
    path = HERE / "forecast.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as file:
            file.write(raw)
    elif sys.argv[1:]:
        raise SystemExit("Use --record only when freezing a new forecast.")
    assert path.read_text() == raw
    for level, panel in panels.items():
        print(level, panel["period"], panel["sites"], panel["witnesses"])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
