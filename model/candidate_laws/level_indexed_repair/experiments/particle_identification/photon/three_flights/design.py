"""Lay out two passive reference rails around archived optical flights."""

from collections import deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
opt = run_path(str(HERE.parent / "field_release/reciprocal_turn/read.py"))
peers = opt["peers"]
original = opt["load"](HERE.parent / "angular_aperture/work/books.json.gz")["cases"]
flights = {
    (sector, turn): opt["follow"](
        original[f"flight/{sector}/{turn}/{sector % 3}/0"]["capture"], 1940
    )
    for sector in (2, 4)
    for turn in (1, -1)
}
source, catch = 1940, 160


def shortest(start, stop, avoid):
    pending = deque([[start]])
    seen = {start}
    while pending:
        path = pending.popleft()
        u = path[-1]
        if u == stop:
            return [source, *path, catch]
        if len(path) == 33:
            continue
        for v in peers(u):
            if v not in avoid and v not in seen and not opt["GRID"]["drains"](202, v):
                seen.add(v)
                pending.append([*path, v])
    raise ValueError((start, stop))


def rails():
    active = {u for path in flights.values() for u in path}
    short = shortest(1943, 1601, active | {1947, 167})
    long = shortest(1947, 167, active | set(short))
    return long, short


if __name__ == "__main__":
    print(flights)
    print(rails())


def lengthen(route, avoid):
    """Replace one internal bond with the other five sides of its physical face."""
    for i in range(2, len(route) - 3):
        a, b = route[i : i + 2]
        for face in (opt_face(a, b), opt_face(b, a)):
            if face[0] != a:
                face = face[::-1]
            if (
                face[0] == a
                and face[-1] == b
                and len(face) == 6
                and not (set(face[1:-1]) & (set(route) | avoid))
                and not any(opt["GRID"]["drains"](202, v) for v in face)
            ):
                return route[:i] + face + route[i + 2 :]
    raise ValueError("No short clear detour")


def opt_face(a, b):
    walk = [a, b]
    while len(walk) <= 8:
        u = walk[-1]
        next_v = peers(u)[(peers(u).index(walk[-2]) + 1) % 3]
        if next_v == a:
            return [walk[0], *reversed(walk[1:])]
        walk.append(next_v)
    raise ValueError(walk)


def fixed_length(first, last, hops, blocked):
    allowed = {last: 0}
    frontier = {last}
    for depth in range(1, hops - 1):
        frontier = {
            v
            for u in frontier
            for v in peers(u)
            if v not in blocked
            and v not in allowed
            and not opt["GRID"]["drains"](202, v)
        }
        allowed.update(dict.fromkeys(frontier, depth))

    def paths(path):
        remaining = hops - len(path) - 1
        u = path[-1]
        if u == last:
            if remaining == 0:
                yield [source, *path, catch]
            return
        for v in peers(u):
            if v not in path and allowed.get(v, hops) <= remaining - 1:
                yield from paths([*path, v])

    yield from paths([first])


def window_rails():
    active = set().union(*flights.values())
    for short in fixed_length(1943, 1601, 16, active | {1947, 167}):
        long = next(fixed_length(1947, 167, 22, active | set(short)), None)
        if long:
            return long, short
    raise ValueError("No two distinct rails.")


def guarded(window):
    active = set().union(*flights.values(), {1603})
    for short in fixed_length(1943, 1601, 16 if window else 12, active | {1947, 167}):
        need = (22,) if window else (22, 26)
        refs = [
            next(fixed_length(1947, 167, k, active | set(short)), None) for k in need
        ]
        if all(refs):
            assert all(1603 not in path for path in [*refs, short])
            return refs, short
    raise ValueError("No guarded rails.")
