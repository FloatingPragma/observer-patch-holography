"""Whole-turn balance comparing the same seven-input reference in each arm."""

from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
r = run_path(str(HERE.parent / "read.py"))
p = run_path(str(HERE.parent / "parts.py"))
C, W, M, J, K = r["PATH"]
L, R = sorted(set(r["chart"](C)) - {W})
(T,) = set(r["chart"](J)) - {M, K}
assert {r["Q"][L], r["Q"][R]} == {-1, 1} and T not in r["Q"]
blanks = [
    Counter(word)
    for word in combinations_with_replacement(r["PATH"], 7)
    if not r["reading"](Counter(word))
]
(B,) = blanks
U, D = (Counter(p["programs"][key]) for key in ("u0", "d0"))
assert B == Counter([C, C, W, M, J, K, K])


def load(*workers):
    return Counter(workers)


assert U + load(C) == B + load(W)
assert D + load(C, M, K) == B + load(J, J, J)


def price(f):
    return sum(r["gain"].get(u, 0) * n for u, n in f.items())


programs = {
    k: Counter(p["programs"][k])
    for k in ("blank", "one-C", "one-second", "u0", "d0", "ud0", "uud0", "udd0")
}
programs.update(
    {"B": B, "BB": B + B, "BBB": B + B + B, "at-L": load(L), "at-R": load(R)}
)
pairs = {
    "U": (U + load(C), B + load(W)),
    "D": (D + load(C), B + load(T)),
    "UD": (U + D + load(L, R), B + B + load(C, T)),
    "UUD": (U + U + D + load(L, R), B + B + B + load(W, T)),
    "UDD": (U + D + D + load(L, R), B + B + B + load(T, T)),
}
for name, (left, right) in pairs.items():
    assert left.total() == right.total()
    programs[name + "/left"] = left
    programs[name + "/right"] = right
programs.update(
    {
        "miss": B + B + B + load(T),
        "replace": B + B + B + load(T, L),
        "return": B + B + B + load(L, R),
    }
)
panel = r["past"]["panel"] | set(r["PATH"])
