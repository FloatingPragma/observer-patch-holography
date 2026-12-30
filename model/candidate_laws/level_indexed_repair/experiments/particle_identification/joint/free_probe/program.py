"""Preparations for a single free, unmarked work probe on the settled chart."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
particle = HERE.parents[1]
zero = (
    particle
    / "charge/transfer/second/extension/continuous/whole_current/three/pointer/zero"
)
source = run_path(str(zero / "program.py"))
previous = source["r"]["past"]
chart, working = previous["C"], previous["W"]
C, W, M, J, K = source["r"]["PATH"]
T, L, R = (source[k] for k in ("T", "L", "R"))
B, U, D = map(Counter, (source[k] for k in ("B", "U", "D")))
programs = {
    "blank": Counter(),
    "W": Counter([W]),
    "T": Counter([T]),
    "TT": Counter([T, T]),
    "LR": Counter([L, R]),
    "B": B,
    "U": U,
    "D": D,
    "BB": B + B,
    "UD": U + D,
    "BBB": B + B + B,
    "UUD": U + U + D,
    "UDD": U + D + D,
}
homes = sorted(previous["p"]["residents"])
