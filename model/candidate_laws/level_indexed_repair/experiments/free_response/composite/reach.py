"""Extend the double hexagon to a three-neighbour receiver."""

from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
lab = runpy.run_path(str(HERE / "verify.py"))


def route(group, contacts):
    w, u, v, z, x, a, b, c, n, y = group
    k, = set(contacts(x)) - {u, y}
    l, = set(contacts(c)) - {b, u}
    e, = set(contacts(l)) & set(contacts(k))
    p, = set(contacts(k)) - {x, e}
    q, = set(contacts(y)) - {x, n}
    d, = set(contacts(p)) & set(contacts(q))
    t, = set(contacts(d)) - {p, q}
    f, = set(contacts(n)) - {y, z}
    g = contacts(f)[(contacts(f).index(n) - 1) % 3]
    h, i = (contacts(g)[(contacts(g).index(f) + j) % 3] for j in (1, 2))
    edges = {w: u, u: w, v: a, z: n, x: u, a: b, b: c, c: u, n: f, y: q,
             k: x, l: e, e: k, p: d, q: d, d: t, t: d, f: g, g: h, h: g, i: g}
    assert len(edges) == 21 and all(j in contacts(i) for i, j in edges.items())
    return edges, (d, p, q, t)


def layouts():
    return lab["guides"](lab["contacts"], lab["Q"], lab["working"])
