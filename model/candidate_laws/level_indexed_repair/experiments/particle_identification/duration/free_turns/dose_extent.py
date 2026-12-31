"""Check a finite implication on the complete Level 202 address graph."""

import ast
from functools import cache
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
DOSE = run_path(str(HERE / "dose_read.py"))
PEER = run_path(str(LAW.parents[1] / "experiments/mamenas_visser_formation/reader.py"))["peer"]


def chart():
    # Keep the pure-Python reader independent of the array simulator.
    tree = ast.parse((LAW / "screen.py").read_text(encoding="utf-8"))
    faces = next(ast.literal_eval(stmt.value) for stmt in tree.body
                 if isinstance(stmt, ast.Assign) and isinstance(stmt.targets[0], ast.Name)
                 and stmt.targets[0].id == "FACES")
    directed = {(f[k], f[(k+1) % 3]): (h, k)
                for h, f in enumerate(faces) for k in range(3)}
    assert len(directed) == 60
    opposite = [[directed[f[(k+1) % 3], f[k]] for k in range(3)] for f in faces]
    return dict(root_neighbor=[[h for h, k in row] for row in opposite],
                root_reciprocal_slot=[[k for h, k in row] for row in opposite])


ROOT = chart()


@cache
def contacts(level, u):
    return tuple(2*PEER(ROOT, level, u//2, side)[0] + 1 - u % 2 for side in range(3))


def lift(u):
    face, local = divmod(u, 2 * 4**4)
    return face * (2 * 4**202) + local


def collar(stations, *, size=661):
    """Only address arithmetic. Never allocate a full sphere."""
    reached = set(stations)
    for _ in range(14):
        extra = set()
        for u in reached:
            sides = contacts(4, u)
            assert tuple(map(lift, sides)) == contacts(202, lift(u))
            extra.update(sides)
        reached.update(extra)
    assert len(reached) == size
    assert sorted(map(lift, reached)) == list(map(lift, sorted(reached)))
    assert len(set(map(lift, reached))) == len(reached)
    assert all(v//2 % 257 != 139 for u in reached for v in (u, lift(u)))
    return reached


def main():
    data = DOSE["load"]()["4"]
    stations = {int(k): v for k, v in data["chart"].items()}
    assert len(stations) == 23
    for u, (near, priority) in stations.items():
        assert tuple(near) == contacts(4, u) and sorted(near) == priority
    reached = collar(stations)
    # Check all branches against the actual signed readings. An unspecified
    # hand may choose the order of its three payments but never a lost side.
    assert len(data["rows"]) == 16
    for name, row in data["rows"].items():
        detour, pattern = map(int, name.split("/"))
        DOSE["check_run"](512, stations, row, detour, pattern)
        steps = DOSE["omissions"](512, pattern, detour, stations)
        for i, losses in enumerate(steps):
            for u, v in losses:
                assert u % 2 == i % 2 and v in contacts(4, u)
                assert v in reached and lift(v) in contacts(202, lift(u))
    print(len(reached), "registers in the closed neighbourhood, 16 source settings")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
