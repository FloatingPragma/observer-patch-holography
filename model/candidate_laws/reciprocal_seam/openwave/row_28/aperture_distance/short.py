"""Two preparations giving the same first six readings to one receiver."""

from fractions import Fraction as F
import json
from . import flashes as f


def entry():
    src, cols, n, depth, *_ = f.pilot.geometry()
    ids = [2, 17, 36, 39]
    rings = {j: f.sky.rim(cols[j], n[j]) for j in ids}
    assert all(len(v) == 6 for v in rings.values())
    assert len({u for ring in rings.values() for e in ring for u in e}) == 24
    assert max(depth[j] for j in ids) <= 3
    sides = f.pilot.signs(cols)

    def compare(i, j, length=2):
        x = {
            e: F(a * g) for h, g in [(36, i), (39, j)] for e, a in cols[h].items() if g
        }

        def readings(z):
            return [[-cols[k][e] * z.get(e, F(0)) for e in rings[k]] for k in ids[:2]]

        old = x
        for k, nxt in enumerate(f.pilot.direct(cols, n, x, length)):
            if k < 2:
                assert not any(any(w) for w in readings(old))
            assert all(len(sides[e]) == 2 for e, c in old.items() if c)
            old = nxt
        return readings(old)

    left, a = compare(1, 0)
    right, b = compare(0, 3)
    assert left == right and any(left)
    assert compare(1, -3) == [[F(0)] * 6, [x - y for x, y in zip(a, b, strict=True)]]
    u, v = map(f.moment, [a, b])
    assert u[0] * v[1] != u[1] * v[0]
    lo, hi = f.sine(u, v)
    late = [compare(i, j, 3)[0] for i, j in [(1, 0), (0, 3)]]
    assert [sum(r) for r in late] == [F(269, 4050), F(103, 1350)]
    assert max(abs(x - y) for x, y in zip(*late)) == F(4, 1215)
    return dict(
        release=src["release"],
        manifests=src["manifests_sha256"],
        ports_sha256=src["ports_sha256"],
        rings=rings,
        first=2,
        next_at_2=[list(map(str, r)) for r in late],
        turns=[[1, 0], [0, 3]],
        return_at_2=list(map(str, left)),
        returns_at_17=[list(map(str, r)) for r in (a, b)],
        sine_half_angle=list(map(str, (lo, hi))),
    )


if __name__ == "__main__":
    print(json.dumps(entry(), indent=2))
