"""Expand the enrolled grants and check both endpoint books of every payment."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "trials.py"))
N, W, P, Z = T["LAB"]["CREW"]
ORDERS = ("PNNWWPNNWP", "NNNNWWWPPP")


def expand(lab, row, answers, order):
    chart = {int(u): sides for u, sides in lab["chart"].items()}
    count = {int(u): list(c) for u, c in row["offsets"].items()}
    ends = {k: list(v) for k, v in row["end"].items()}
    crew = (N, W, P, Z)
    source = iter(row["tickets"])
    delivered = []

    def issue(u, v, k, i):
        count[u][0] += 1
        count[v][1] += 1
        assert chart[u][0][k] == v and chart[v][1][i - 3] == u
        delivered.append([u, v, k, i, count[u][0], count[v][1]])

    def original(n):
        start = len(delivered)
        while n:
            u, v, k, i, _, _ = next(source)
            issue(u, v, k, i)
            n -= int(v not in crew)
        return delivered[start:]

    original(1)
    windows = []
    for s, _ in answers:
        original_part = original(28)
        hands = {
            v: (lab["preparation"]["start"][str(v)][1] + k) % 3
            for v, k in zip(crew, s, strict=True)
        }
        initial = hands.copy()
        start = len(delivered)
        for letter in order:
            u = crew["NWPZ".index(letter)]
            while u in hands:
                k = hands[u]
                hands[u] = (k + 1) % 3
                v = chart[u][0][k]
                issue(u, v, k, 3 + chart[v][1].index(u))
                u = v
            ends[str(u)][0] += 1
        added = delivered[start:]
        assert hands == initial
        assert Counter(t[0] for t in added) == {N: 9, W: 6, P: 6, Z: 3}
        assert sum(t[1] == N for t in added) == 5
        windows.append((original_part, added))
    assert not list(source)
    return delivered, ends, windows
