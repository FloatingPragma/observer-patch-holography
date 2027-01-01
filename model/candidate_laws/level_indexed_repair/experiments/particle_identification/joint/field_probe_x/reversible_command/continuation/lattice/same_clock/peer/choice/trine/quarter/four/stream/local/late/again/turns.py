"""Integral turn certificates on the 22 working stations."""

from collections import Counter
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE.parent / "check.py"))
P = L["P"]
ORIGIN = 19061399


def image(near, x):
    return tuple(
        3 * x[i] - sum(x[j] for j in peers if j < len(x))
        for i, peers in enumerate(near)
    )


def certificate(row, cost=None):
    near, _ = P["chart"](row)
    assert all(
        near[j].count(i) == 1 for i, r in enumerate(near) for j in r if j < len(near)
    )
    h = P["H"][:21] + (P["H"][0] // 3,)
    assert len(h) == len(near) == 22 and min(h) > 0
    assert image(near, h) == (ORIGIN,) + (0,) * 21 and gcd(h[0], ORIGIN) == 1
    if cost is None:
        cost = 8 if row["key"] == "A" else 3
    x = (0,) * 22
    while True:
        y = tuple(
            (sum(x[j] for j in peers if j < 22) + (cost if i == 0 else 0) + 2) // 3
            for i, peers in enumerate(near)
        )
        if x == y:
            break
        assert all(a <= b <= c for a, b, c in zip(x, y, h, strict=True))
        x = y
    g = image(near, x)
    assert g[0] == cost + 1 and g[11] == 1 and sum(g) == cost + 22 and min(g) >= 0
    advances = tuple(3 * a - b for a, b in zip(x, g, strict=True))
    assert (advances[0], advances[11]) == ((9, 8) if cost == 8 else (5, 5))
    return x, g, advances


def schedule(row, control=False, cost=None):
    _, g, _ = certificate(row, cost)
    rest = [i for i, n in enumerate(g) if i not in (0, 11) for _ in range(n)]
    if (row["key"] == "C") != control:
        return [11, 0] + rest
    return [11] + rest + [0]


def rooted(row, choice):
    near, _ = P["chart"](row)
    h = []
    for i in range(len(near)):
        codes = bytes.fromhex(row["words"][i] + row["warm"][i] + choice["words"][i])
        d = next(code for code in reversed(codes) if code < 3)
        assert d == (row["first"][i] + sum(c < 3 for c in codes) - 1) % 3
        h.append((d + 1) % 3)
    for i in range(22):
        j = i
        for _ in range(22):
            if j == 22:
                break
            j = near[j][h[j] - 1]
        assert j == 22
    return tuple(h)


def check_turns(row, choice):
    near, _ = P["chart"](row)
    x, g, _ = certificate(row)
    h = rooted(row, choice)
    # Large origin-only result is checked by grouped counts.
    assert P["drain"](near, h, {0: ORIGIN}) == (3 * P["H"][0], h)
    assert P["drain"](near, h, dict(enumerate(g))) == (3 * x[0], h)
    total = Counter(schedule(row))
    total[0] += sum(L["SPLITS"][row["key"]][0][:2])
    assert tuple(total[i] for i in range(22)) == g
    return h
