"""Exact planar and spatial sign-pattern controls."""

from itertools import product


def disk_readings(points, center, radius_squared):
    return sum(
        1 << i
        for i, p in enumerate(points)
        if sum((a - b) ** 2 for a, b in zip(p, center)) <= radius_squared
    )


def examples():
    # Coordinates are doubled so the small planar discs can use half-unit centers.
    plane = [(-4, 0), (0, 2), (0, -2), (4, 0)]
    fifteen = {}
    for center in product(range(-10, 11), repeat=2):
        d = [sum((a - b) ** 2 for a, b in zip(p, center)) for p in plane]
        for r2 in sorted({0, *d}):
            mask = disk_readings(plane, center, r2)
            fifteen.setdefault(mask, [*center, r2])
    assert set(fifteen) == set(range(16)) - {9}
    tetrahedron = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    sixteen = {}
    for mask in range(16):
        sources = [p for i, p in enumerate(tetrahedron) if mask & (1 << i)]
        center = [sum(p[k] for p in sources) for k in range(3)]
        count = len(sources)
        r2 = sum(x * x for x in center) - 1 + 2 * count if count else 1
        assert disk_readings(tetrahedron, center, r2) == mask
        sixteen[mask] = [*center, r2]
        # Four unit plane directions v/sqrt(3) with all offsets zero.
        # Choose x=-sqrt(3)*center so t-n.x=t+v.center.
        t = count - 2
        assert (
            sum(
                1 << i
                for i, p in enumerate(tetrahedron)
                if t + sum(a * b for a, b in zip(p, center)) >= 0
            )
            == mask
        )
    return dict(
        planarEmitters=plane,
        planarDiscsForFifteen=fifteen,
        tetrahedralEmitters=tetrahedron,
        spatialBallsForSixteen=sixteen,
    )
