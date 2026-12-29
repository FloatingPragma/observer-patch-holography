"""Independent unit-sphere chart for the instrument's nine enrolled directions."""

from decimal import Decimal as D, localcontext
from functools import cache
from math import atan2, degrees
from pathlib import Path
import ast

LEVEL = 202
HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if (p / "screen.py").is_file())
# Load only the same oriented face list used by the reference screen.
tree = ast.parse((LAW / "screen.py").read_text())
FACES = next(
    ast.literal_eval(s.value)
    for s in tree.body
    if isinstance(s, ast.Assign)
    and any(isinstance(t, ast.Name) and t.id == "FACES" for t in s.targets)
)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def cross(x, y):
    return tuple(
        x[(i + 1) % 3] * y[(i + 2) % 3] - x[(i + 2) % 3] * y[(i + 1) % 3]
        for i in range(3)
    )


def norm(x):
    return dot(x, x).sqrt()


def unit(x):
    n = norm(x)
    return tuple(a / n for a in x)


def surface(roster, targets, precision):
    with localcontext() as ctx:
        ctx.prec = precision
        root = {0: (D(0), D(0), D(1))}
        v = D(5).sqrt()
        co = (v - 1) / 4
        si = (1 - co**2).sqrt()
        x, y = D(1), D(0)
        for h in (1, 2, 4, 6, 3):
            root[h] = (2 * x / v, 2 * y / v, 1 / v)
            x, y = x * co - y * si, x * si + y * co
        adj = {i: set() for i in range(12)}
        for a, b, c in FACES:
            for h, k in ((a, b), (b, c), (c, a)):
                adj[h].add(k)
                adj[k].add(h)
        for h in list(root):
            (antipode,) = set(adj) - {h} - adj[h] - set.union(*(adj[z] for z in adj[h]))
            root[antipode] = tuple(-t for t in root[h])
        assert all(
            abs(dot(root[h], root[k]) - 1 / v) < D(10) ** (4 - precision)
            for h in adj
            for k in adj[h]
        )

        @cache
        def centre(address):
            triangle = address // 2
            face, digits = divmod(triangle, 4**LEVEL)
            corners = [root[h] for h in FACES[face]]
            for shift in reversed(range(LEVEL)):
                which = (digits >> (2 * shift)) & 3
                mid = [
                    unit(tuple(a + b for a, b in zip(corners[i], corners[(i + 1) % 3])))
                    for i in range(3)
                ]
                corners = (
                    mid
                    if which == 3
                    else [corners[which], mid[which], mid[(which - 1) % 3]]
                )
            return unit(tuple(sum(z) for z in zip(*corners)))

        p = centre(2)
        radii = []
        chord2 = []
        bearings = []
        for h in targets:
            vertex = centre(h)
            radial = cross(p, vertex)
            radii.append(atan2(float(norm(radial)), float(dot(p, vertex))))
            chord2.append(sum((x - y) ** 2 for x, y in zip(p, vertex)))
            incoming = roster[str(h)]["incoming"]
            table = {}
            for source in incoming:
                ray = cross(centre(source), vertex)
                sine = norm(cross(radial, ray)) / (norm(radial) * norm(ray))
                cosine = dot(radial, ray) / (norm(radial) * norm(ray))
                table[source] = (
                    degrees(atan2(float(sine), float(cosine))),
                    float(sine),
                )
            bearings.append(table)
        return radii[1] / radii[0], float(chord2[1] / chord2[0]), bearings


def check(roster, targets):
    first = surface(roster, targets, 110)
    second = surface(roster, targets, 160)
    assert first == second
    ratio, area, angles = first
    print(
        f"Supplied screen chart: centre-distance ratio C/B {ratio:.10f}, cap-area ratio {area:.10f}."
    )
    for h, row in zip(targets, angles):
        print(
            str(h)[-6:],
            {str(k)[-6:]: tuple(round(x, 7) for x in vals) for k, vals in row.items()},
        )
    return first
