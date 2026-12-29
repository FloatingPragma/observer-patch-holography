"""Match signed branches on one physical three-door junction."""

from itertools import combinations
from pathlib import Path
from runpy import run_path
from typing import NamedTuple

HERE = Path(__file__).resolve().parent
geom = run_path(str(HERE / "pair_guides.py"))
near, after = geom["near"], geom["after"]
FUNDS = ("", "WW", "WC", "CC")
drains = geom["grid"]["drains"]


class Arm(NamedTuple):
    w: int
    a: int
    b: int
    c: int
    i: int
    j: int
    k: int
    t: int
    o: int
    v: int
    f: int
    l: int
    h: int
    s: int
    z: int

    def preparation(self, p):
        w, a, b, c, i, j, k, t, o, v, f, l, h, s, z = self
        return {w: a, a: w, b: i, c: w, i: j, j: k, k: a, t: p, o: b, f: c, s: f}

    def grants(self, name):
        return [self.w if label == "W" else self.c for label in name]


def branch(core, p):
    w, a, b, c, i, j, k, t = core
    o, v, l, h = after(b, i), after(c, w), after(k, a), after(i, j)
    f = after(c, v)
    s = after(f, c)
    assert after(t, p) == a and after(b, o) == w
    return Arm(*core, o, v, f, l, h, s, after(s, f))


def places(q):
    cores = [core[:8] for core, arc in geom["guides"](q)]
    for left, right in combinations(cores, 2):
        if q[left[7]] == q[right[7]] or set(left) & set(right):
            continue
        shared = (set(near(left[7])) & set(near(right[7]))) - set(left + right)
        if not shared:
            continue
        p, = shared
        third, = (u for u in near(p) if u not in q)
        first = after(p, third)
        x, y = sorted((branch(left, p), branch(right, p)), key=lambda a: a.t != first)
        assert after(p, x.t) == y.t and p not in q
        assert all(u not in q for u in (x.b, y.b, x.s, y.s))
        assert len(set(x + y + (p,))) == 31
        assert all(not geom["grid"]["drains"](202, u) for u in x + y + (p,))
        yield p, x, y
