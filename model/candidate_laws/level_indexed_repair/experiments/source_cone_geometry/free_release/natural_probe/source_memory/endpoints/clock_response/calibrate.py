"""Compute exact grounded response columns from the paid door roster."""

from math import lcm
from pathlib import Path
from runpy import run_path
import sys

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "instrument.py"))


def solve(level):
    row, chart, sites = LAB["panel"](level)
    homes = sorted(chart)
    idx = {h: i for i, h in enumerate(homes)}
    matrix = fmpz_mat(len(homes), len(homes))
    sources = fmpz_mat(len(homes), len(sites))
    for h, i in idx.items():
        matrix[i, i] = 3
        for v in chart[h][0]:
            if v != row["sink"]:
                matrix[i, idx[v]] -= 1
    for j, h in enumerate(sites):
        sources[idx[h], j] = 3
    answer = matrix.solve(sources)
    columns = {}
    for j, y in enumerate(sites):
        col = [answer[i, j] for i in range(len(homes))]
        scale = lcm(*(int(v.denominator) for v in col))
        columns[y] = [scale, [int(v * scale) for v in col]]
    return columns


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    LAB["archive"](
        HERE / "columns.json.gz", {n: solve(n) for n in (1, 2)}, bool(sys.argv[1:])
    )
