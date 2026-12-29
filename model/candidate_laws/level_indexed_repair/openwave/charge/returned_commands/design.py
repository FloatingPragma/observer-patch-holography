"""Select the first archived solo release at each catcher and the nine-grant programs."""

import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
LAB = HERE.parents[2]
SOLO = HERE.parent / "single_parent_preparation"
CROSS = (
    LAB
    / "experiments/particle_identification/joint/exit_charge/return_clock/two_products/crossover"
)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def panel():
    obj = load(CROSS / "books.json.gz")
    singles = load(SOLO / "books.json.gz")[0]["rows"]
    cases = {}
    for j, target in enumerate(obj["rim"]):
        cases[target] = next(
            (j, key, branch)
            for key, rows in singles.items()
            for branch, words in rows.items()
            if str(target) in words
        )
    return obj, cases


def commands(ring, j):
    donors = [ring[(i + j) % 6] for i in (0, 0, 0, 0, 1, 1, 3, 5, 5)]
    return {"A": donors, "B": list(reversed(donors))}
