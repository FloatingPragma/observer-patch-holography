"""Independent interval certificates for the conditional L3-1804 travel bound."""

from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path

from flint import arb, ctx

from ...chime.sphere import sphere

HERE = Path(__file__).parent
OPTICS = HERE.parent / "optical_response"
KEY = "L3-1804"


def directions():
    # Reconstruct the supplied angular chart by subdividing planar parent
    # faces before normalizing. The original icosahedron has inner products
    # 1, 1/sqrt(5), -1/sqrt(5), -1 at graph distances 0 through 3.
    faces = sphere(0).tolist()
    neighbours = [set() for _ in range(12)]
    for f in faces:
        for i, j in combinations(f, 2):
            neighbours[i].add(j)
            neighbours[j].add(i)
    c = 1 / arb(5).sqrt()

    def root(i, j):
        if i == j:
            return arb(1)
        if j in neighbours[i]:
            return c
        return -c if neighbours[i] & neighbours[j] else arb(-1)

    weights = [[int(i == j) for i in range(12)] for j in range(12)]
    for level in range(1, 4):
        edges = {tuple(sorted(e)) for f in faces for e in combinations(f, 2)}
        added = [
            [a + b for a, b in zip(weights[i], weights[j])] for i, j in sorted(edges)
        ]
        weights = [[2 * v for v in row] for row in weights] + added
        faces = sphere(level).tolist()
    assert len(weights) == 642 and all(sum(w) == 8 for w in weights)
    # Every final edge must be one step in the parent barycentric lattice.
    for f in faces:
        for i, j in combinations(f, 2):
            assert sum(abs(a - b) for a, b in zip(weights[i], weights[j])) == 2

    @lru_cache(None)
    def raw(i, j):
        return sum(
            a * b * root(k, h)
            for k, a in enumerate(weights[i])
            if a
            for h, b in enumerate(weights[j])
            if b
        )

    def dot(i, j):
        return raw(i, j) / (raw(i, i) * raw(j, j)).sqrt()

    return faces, dot


def certify(faces, dot, stations, axes, lower):
    for left, right, (i, j), gap in zip(
        stations[:-1], stations[1:], axes, lower, strict=True
    ):
        norm = (2 - 2 * dot(i, j)).sqrt()

        def projection(k):
            return (dot(i, k) - dot(j, k)) / norm

        # A normalized convex combination has at least the smallest positive
        # projection, or at most the largest negative one. Thus the gap covers
        # the whole spherical triangles, even their joint spherical hull.
        x = [projection(k) for home in left for k in faces[home]]
        y = [projection(k) for home in right for k in faces[home]]
        assert all(v > 0 for v in x) and all(v < 0 for v in y)
        assert all((a - b) * 10**6 > gap for a, b in product(x, y))
    return sum(lower) / arb(10**6)


def test_three_legs():
    data = json.loads((HERE / "routes.json").read_bytes(), parse_float=arb)[KEY]
    tour = data["best"][0]
    path = tour["moves"]
    assert all(a[3] == b[2] for a, b in zip(path, path[1:] + path[:1]))
    assert [path[i][2] for i in tour["stops"]] == [494, 506, 500]
    assert [path[i - 1][2] for i in tour["stops"]] == [489, 485, 503]
    # Both endpoint events occur on 494's clock. Allow its entire first
    # and last writes, regardless of the slots, waiting or other clocks.
    assert (path[0][0], path[-1][0]) == (199, 201)
    budget = path[-1][0] - path[0][0] + 1
    assert budget == tour["budget"] == 3
    with ctx.workprec(128):
        faces, dot = directions()
        local = certify(
            faces,
            dot,
            [(494,), (506,), (500,), (494,)],
            [(444, 136), (136, 297), (297, 444)],
            [154773, 160878, 156361],
        )
        # Keep the launch at 494. Give each incoming measurement the
        # additional freedom of the sending partner's entire triangle.
        wide = certify(
            faces,
            dot,
            [(494,), (506, 485), (500, 503), (494, 489)],
            [(55, 303), (446, 297), (297, 55)],
            [120843, 140097, 128016],
        )
        assert local > sum(tour["gaps"]) > arb("0.47199")
        floor = arb("18.05608")
        assert data["floor"] > floor
        assert floor * local > arb("8.5226")
        assert floor * wide > arb("7.0230")
        assert floor * wide / 2 > budget
        # Independent of the stored sky net, and with only the short slab
        # bound, the conservative all-window floor still suffices.
        assert arb("17.5") * wide / 2 > budget


def test_wall_floor_without_sky_grid():
    # The addition theorem gives sum_m Y_lm^2 = 2l+1 in the chosen
    # normalization. Enclose each fitted sky everywhere by Cauchy-Schwarz.
    # These certificates concern model parameters, not detector uncertainty.
    with ctx.workprec(128):
        windows = json.loads((OPTICS / "sampling.json").read_bytes(), parse_float=arb)[
            "cases"
        ][KEY]
        radius = json.loads((OPTICS / "angular.json").read_bytes(), parse_float=arb)[
            "panels"
        ]["L3"]["chart"]["r0"]
        assert radius > arb("16.41")
        assert set(windows) == {"2-8", "9-24", "25-64", "65+"}
        for label, profile in windows.items():
            c = profile["parity"]["coeff"]
            assert len(c) == 25
            width = sum(
                ((2 * h + 1) * sum(x * x for x in c[h * h : (h + 1) ** 2])).sqrt()
                for h in range(1, 5)
            )
            assert c[0] - width > 0
            floor = radius / (c[0] + width).sqrt()
            assert floor > arb("17.5")
            if label == "65+":
                assert c[0] + width < arb("0.50482")
                assert floor > arb("23.09")
