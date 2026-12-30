"""Programs for the two source comparisons at four matched backgrounds."""

from pathlib import Path
from runpy import run_path
from collections import Counter

HERE = Path(__file__).resolve().parent
parent = run_path(str(HERE.parent / "program.py"))
W, T, L, R = (parent[k] for k in ("W", "T", "L", "R"))
inputs = {
    "blank": Counter(),
    "W": Counter([W]),
    "T": Counter([T]),
    "L": Counter([L]),
    "R": Counter([R]),
    "TT": Counter([T, T]),
    "LR": Counter([L, R]),
    "U": parent["U"],
    "D": parent["D"],
    "B": parent["B"],
}
references = [Counter()]
for _ in range(3):
    references.append(references[-1] + parent["B"])
programs = {
    f"{n}/{key}": baseline + funds
    for n, baseline in enumerate(references)
    for key, funds in inputs.items()
}
