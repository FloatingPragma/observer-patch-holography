"""Periodic laboratory background on a regular part of the actual contact graph."""

from functools import cache
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace


HERE = Path(__file__).resolve().parent
legacy = HERE.parent / "two_remaining"
discs = run_path(str(legacy / "mirror.py"))
FILE = HERE / "passage.json.gz"
STEPS = ((1, 0), (0, 1), (-1, -1))
HANDS = {"A": ((0, 0), (2, 2)), "B": ((1, 0), (1, 1)), "C": ((0, 0), (0, 2))}
SOURCE = {
    ("A", 1): ((-2, -1), (-1, -1)),
    ("A", -1): ((1, 2), (0, 1)),
    ("B", 1): ((-1, 1), (0, 1)),
    ("B", -1): ((0, 0), (1, 0)),
}


def add(x, y, scale=1):
    return x[0] + scale * y[0], x[1] + scale * y[1]


def line(j):
    return j, 2 * j


def sources(mode, setting):
    """Location of the leading reading and the sign. Meet at the origin."""
    direction = -1 if mode == "B" else 1
    if setting == "blank":
        return []
    if setting.startswith("meet"):
        n = int(setting[-1])
        return [(-direction * sign * n, sign) for sign in (1, -1)]
    sign = 1 if setting.endswith("+") else -1
    n = 1 if setting.startswith("pass") else 0
    return [(-direction * sign * n, sign)]


def trials():
    for level in (5, 202):
        for rotation in range(3):
            for descending in (False, True):
                for mode in HANDS:
                    settings = ["blank", "+", "-"]
                    if mode != "C":
                        settings.extend(["pass+", "pass-", "meet1", "meet2"])
                    if mode == "A":
                        settings.extend(["stock+", "stock-", "side+", "side-"])
                    for setting in settings:
                        yield level, rotation, descending, mode, setting


@cache
def chart(level, rotation, wide=False):
    disc = discs["chart"](level)
    if wide and level == 202:
        radius = disc.radius + 1
        distance = discs["region"]["region"](disc.home, radius)
        assert not any(h % 257 == 139 for h in distance)
        assert not discs["region"]["grid"]["protected"](level).intersection(distance)
        disc = SimpleNamespace(home=disc.home, radius=radius, distance=distance)
    xy = {disc.home: (0, 0)}
    offset = {disc.home: rotation}
    for h, distance in sorted(disc.distance.items(), key=lambda row: row[1]):
        if distance >= disc.radius:
            continue
        for k, v in enumerate(discs["near"](h)):
            i = (k + offset[h]) % 3
            coord = add(xy[h], STEPS[i], 1 - 2 * (distance % 2))
            assert xy.setdefault(v, coord) == coord
            twist = (i - discs["near"](v).index(h)) % 3
            assert offset.setdefault(v, twist) == twist
    assert len(set(xy.values())) == len(disc.distance)
    return disc, xy, offset


def span(level):
    return (5, 10) if level == 5 else (9, 16)


def setup(level, rotation, mode, setting, wide=False):
    disc, xy, offset = chart(level, rotation, wide)
    homes = {z: h for h, z in xy.items()}
    sides, excess = {}, {}
    for h, (a, b) in xy.items():
        parity = disc.distance[h] % 2
        sides[h] = (HANDS[mode][parity][b % 2] - offset[h]) % 3
        excess[h] = 0 if parity else 1 + b % 2
    for j, sign in sources(mode, setting):
        r, y = SOURCE["A" if mode == "C" else mode, sign]
        x = line(j)
        if not setting.startswith("side"):
            excess[homes[x]] += sign
            excess[homes[add(x, r)]] -= sign
        if not setting.startswith("stock"):
            for z in (r, y):
                h = homes[add(x, z)]
                sides[h] = (sides[h] + sign) % 3
    assert 0 <= min(excess.values()) and max(excess.values()) <= 3
    return sides, excess
