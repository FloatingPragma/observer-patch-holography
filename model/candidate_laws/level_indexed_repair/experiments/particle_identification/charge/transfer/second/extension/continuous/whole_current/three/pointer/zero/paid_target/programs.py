"""Exact source recipes and fixed probe sites on the original five-worker preparation."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
base = run_path(str(HERE.parent / "program.py"))
B, U, D = (base[name] for name in ("B", "U", "D"))
W, T, L, R = (base[name] for name in ("W", "T", "L", "R"))
PROBE, BUYER = 32676884, 32674332
X, FAR = 32676889, 32676979
three = B + B + B

programs = {
    "blank": Counter(),
    "B": B,
    "U": U,
    "D": D,
    "BB": B + B,
    "UD": U + D,
    "BBB": three,
    "UUD": U + U + D,
    "UDD": U + D + D,
    "2B+U": B + B + U,
    "2B+D": B + B + D,
    "B+UU": B + U + U,
    "B+UD": B + U + D,
    "B+DD": B + D + D,
}
for name, sites in {
    "W": [W],
    "T": [T],
    "TT": [T, T],
    "LR": [L, R],
    "WT": [W, T],
    "WW": [W, W],
}.items():
    programs["3B+" + name] = three + Counter(sites)
# Directly repeat the earlier left-hand triple completions on this new detector.
for name in ("UUD", "UDD"):
    programs[name + "+LR"] = base["programs"][name + "/left"]
