"""Bind Hinge to the native 20 and 80 federations and deliver marked records."""

from functools import cache
import json
from pathlib import Path

from ..fold import architecture
from .issued import actuator
from .screen import Screen
from .seam_refinement import segment


def triangles(screen, at, v):
    """Match ordered triples, allowing cyclic rotation only."""
    ids = {face[r:] + face[:r]: h for h, face in at.items() for r in range(3)}
    assignment = [ids[tuple(v[i] for i in triangle)] for triangle in screen.homes]
    if set(assignment) != set(at):
        raise ValueError("Not a bijection of oriented cells")
    return assignment


def atlas():
    bridges = architecture.bind()
    root = Path(__file__).parent
    names = json.loads((root / "records/reference_20.json").read_text())[
        "home_of_screen"
    ]
    s, fine = Screen(0), Screen(1)
    old, new = bridges[20], bridges[80]
    vertices = {}
    for v in range(12):
        faces = [set(old.mesh[3][names[h]]) for h, t in enumerate(s.homes) if v in t]
        (corner,) = set.intersection(*faces)
        vertices[v] = corner
    assert triangles(s, old.mesh[3], vertices) == names

    def midpoints(at):
        return {i: {j for t in at if i in t for j in t if j >= 12} for i in range(12)}

    ours = midpoints(fine.homes)
    theirs = midpoints(new.mesh[3].values())
    for i in range(12):
        for j in range(i):
            if common := ours[i] & ours[j]:
                (k,) = common
                (native,) = theirs[vertices[i]] & theirs[vertices[j]]
                vertices[k] = native
    children = triangles(fine, new.mesh[3], vertices)
    assert [h // 4 for h in children] == [names[h // 4] for h in range(80)]
    return ((s, old, names), (fine, new, children))


@cache
def pulse(f, g, p, w):
    """Both authors measure the physical pulse. Equal chart/code combinations reuse the calibration."""
    x = actuator.send(p, w, f, actuator.motor.P - actuator.motor.phi)
    y = x[[f.index(k) for k in g] + [12]]
    first = actuator.decode(actuator.meter(x), f)
    second = actuator.decode(actuator.meter(y), g)
    assert first == second == (p, w)
    return second


def frames(level, h, j):
    _, bridge, names = level
    i, n = names[h], names[j]
    key = next(key for key, pair in bridge.desk.items() if pair == (i, n))
    c, b = bridge.mesh[5][key]
    assert bridge.mesh[4][b, c] == n
    return tuple(bridge.mesh[2][u, c] for u in (i, n))


def certify():
    levels = atlas()
    count = 0
    for level in levels:
        for h, neighbors in enumerate(level[0].across):
            for other in neighbors:
                f, g = frames(level, h, other)
                for p, w in actuator.CODES:
                    assert pulse(f, g, p, w) == (p, w)
                    count += 1
    s = levels[0][0]
    matches = 0
    for h, neighbors in enumerate(s.across):
        for j in neighbors:
            for bit in (0, 1):
                child, a, other, b = segment((s, levels[1][0]), h, j, [bit])
                assert child // 4 == h and other // 4 == j
                for p, w in actuator.CODES:
                    assert pulse(*frames(levels[0], h, j), p, w) == pulse(
                        *frames(levels[1], child, other), p, w
                    )
                    matches += 1
    return count, matches


if __name__ == "__main__":
    print(certify())
