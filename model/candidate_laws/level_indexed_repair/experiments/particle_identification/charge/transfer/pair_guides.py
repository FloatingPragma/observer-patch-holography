"""Choose two neighbouring rings on the physical chart of the calibrated meter."""

from collections import deque
from functools import cache
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
grid = run_path(str(HERE.parents[1] / "levels.py"))
FILE = HERE / "pair.json.gz"
SETTINGS = ("blank", "one", "pair", "split", "neutral", "gap")


@cache
def near(u):
    return tuple(grid["door"](202, u, k)[0] for k in range(3))


@cache
def clear(u):
    return all(not grid["drains"](202, v) for v in (u, *near(u)))


def after(u, v):
    return near(u)[(near(u).index(v) + 1) % 3]


def outside(x, y, rings):
    queue = deque([(x,)])
    seen = {*rings, x}
    while queue:
        path = queue.popleft()
        if path[-1] == y:
            return path
        for v in near(path[-1]):
            if v not in seen and clear(v):
                seen.add(v)
                queue.append(path + (v,))
    raise ValueError("No exterior connection")


def mirrors(core):
    w, a, b, c, i, j, k, t, d, f = core
    aims = {v: u for u in core for v in near(u) if v not in core}
    o, x = after(b, i), after(after(c, w), c)
    m = after(o, b)
    left, right = after(after(k, a), k), after(after(f, c), f)
    assert len(aims) == 8 and after(o, m) == x
    assert len({*core, *aims, m, x, left, right}) == 22
    if not all(map(clear, (*aims, m, x, left, right))):
        return None
    aims.update({x: o, m: o})
    path = outside(left, right, (*core, *aims))
    mid = len(path) // 2
    assert len(path) % 2 == 1
    for n, u in enumerate(path):
        if n != mid:
            aims[u] = path[n + 1 if n < mid else n - 1]
    return aims, path, m, x


def guides(q):
    for w in sorted(q):
        for a in near(w):
            b, c = after(w, a), after(w, after(w, a))
            t = after(a, w)
            if q.get(t) != 3 - q[w]:
                continue
            k = after(a, t)
            for i in near(b):
                for j in near(i):
                    if k not in near(j) or any(v in q for v in (b, i, j, k)):
                        continue
                    for d in near(t):
                        for f in near(d):
                            core = (w, a, b, c, i, j, k, t, d, f)
                            if c not in near(f) or len(set(core)) != 10:
                                continue
                            x, y = after(k, a), after(c, w)
                            if len({*core, x, y}) != 12 or not all(map(clear, (*core, x, y))):
                                continue
                            yield core, outside(x, y, core)
