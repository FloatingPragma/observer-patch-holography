"""Select passive reference turns that keep all working holdings fixed."""

from pathlib import Path
from runpy import run_path
from itertools import combinations

HERE = Path(__file__).resolve().parent
prior = run_path(str(HERE.parent / "design.py"))
base = prior["flights"]
peers = prior["peers"]
safety = {1603}
science_sides = {2027, 2000, 1827, 1830}
protected = set().union(*base.values(), science_sides, safety)


def spurs(path, avoid):
    available = []
    for u, v in zip(path[1:-1], path[2:]):
        sides = peers(u)
        f = sides[sides.index(v) - 1]
        if (
            f not in avoid
            and f not in path
            and not prior["opt"]["GRID"]["drains"](202, f)
            and f not in {s for _, s in available}
        ):
            available.append((u, f))
    return available


def find():
    paths = prior["fixed_length"]
    for start_length in (14, 16):
        required = (26 - start_length) // 2
        for p in paths(1943, 1601, start_length, protected | {1947, 167}):
            candidates = spurs(p, protected | {1947, 167})
            if len(candidates) < required:
                continue
            for turns in combinations(candidates, required):
                forbidden = protected | set(p) | {f for _, f in turns}
                long = next(paths(1947, 167, 30, forbidden), None)
                if long:
                    return p, turns, long
    raise ValueError("no geometry")


if __name__ == "__main__":
    print(find())

SCIENCE_TURNS = ((2004, 2027), (2007, 2000), (1988, 1827), (1825, 1830))


def expand(route, turns, mask):
    turns = {g: f for j, (g, f) in enumerate(turns) if mask >> j & 1}
    out = []
    for u in route:
        out.append(u)
        if u in turns:
            out.extend((turns[u], u))
    return out


def experiments():
    for (sector, sense), route in base.items():
        yield f"s{sector}.{sense}", route, (), 0
    for result in range(16):
        yield f"g{result}", base[2, 1], SCIENCE_TURNS, result


def key(target, setting, block, priority):
    return f"{target}/{setting}/{block}/{int(priority)}"
