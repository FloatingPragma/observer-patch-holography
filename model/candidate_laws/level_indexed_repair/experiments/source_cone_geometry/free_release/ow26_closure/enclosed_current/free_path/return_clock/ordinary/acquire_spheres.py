"""Whole-sphere survey and blind comparison of paid captures."""

from itertools import product
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire_capture.py"))
A = LAB["A"]
buy = LAB["buy"]
candidates = run_path(str(HERE / "select_routes.py"))["candidates"]


def measure(base, sites, reverse):
    c, a, b, f, u, v, w, x, y = sites
    data = {}
    for left, right in product((0, 1), repeat=2):
        funds = {u: 1+left, v: 1+right}
        if not left:
            funds[x] = 1
        if not right:
            funds[y] = 1
        armed, flight = buy(base, funds, reverse)
        exposure = {u: 6, v: 6, f: 10}
        row = {"flight": flight}
        for h in (a, b):
            row[str(h)] = [buy(armed, {h: n}, reverse)[1] for n in (1, 2)]
        row["clock"] = buy(armed, exposure | {w: 2}, reverse)[1]
        row["silent"] = buy(armed, exposure, reverse)[1]
        data[f"{left}{right}"] = row
    return data


def panel(level, seed):
    mesh = A["prepare"](level, seed=seed)
    mesh.stock[:] = 0
    mesh.mask[:] = 0
    chart = {int(h): mesh.near[h].tolist() for h in np.flatnonzero(mesh.active)}
    base = A["Settlement"](mesh).advance()
    probes = {}
    for h in chart:
        probes[str(h)] = buy(base, {h: 2}, False)[1]
        assert probes[str(h)] == buy(base, {h: 2}, True)[1]
    result = {}
    for sites in candidates(chart, probes):
        name = "/".join(map(str, sites))
        result[name] = measure(base, sites, False)
        assert result[name] == measure(base, sites, True)
    print(level, seed, len(chart), "probes", len(result), "pairs", flush=True)
    return {"chart": {str(h): v for h, v in chart.items()},
            "sink": mesh.sink, "probes": probes, "pairs": result}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions and run without arguments.")
    records = {f"{level}/{seed}": panel(level, seed)
               for level in range(4) for seed in (1477, 2026)}
    LAB["LAB"]["save"](HERE / "spheres.json.gz", records, bool(sys.argv[1:]))
