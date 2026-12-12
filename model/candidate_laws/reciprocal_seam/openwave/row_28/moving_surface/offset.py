"""Distinguish an electric area reading from normal motion on a fixed chart."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from model.candidate_laws.reciprocal_seam.openwave.row_28.operational_endpoint import (
    read as loop,
)
from model.candidate_laws.reciprocal_seam.openwave.row_28.redistribution.read import (
    from_seams,
)


def first(c, b):
    seams = [Q(0)] * len(c.seams)
    for col, value in zip(c.curl, b, strict=True):
        for i, sign in col.items():
            seams[i] += sign * value / 3
    return seams


def background(c, face, strength, last):
    """B initially supported on two rims with opposite flux. E initially zero."""
    b = [Q(0)] * len(c.curl)
    b[0], b[1] = -strength / c.areas[0], strength / c.areas[1]
    assert sum(x * a for x, a in zip(b, c.areas, strict=True)) == 0
    seams = first(c, b)
    assert from_seams(c, seams) == b
    assert seams == first(c, [x + 1 for x in b])
    assert any(seams) == bool(strength)

    # An independent initial-value replay. Compare two copies sharing b.
    # The difference is taken after reading each full trajectory.
    def panel(probe):
        field = b.copy()
        e = [Q(probe * c.curl[face].get(i, 0)) for i in range(len(c.seams))]
        result = []
        for _ in range(last + 1):
            diffs = [Q(loop.dot(col, e)) for col in c.curl]
            result.append(diffs[face])
            field = [
                v - g / (3 * a) for v, g, a in zip(field, diffs, c.areas, strict=True)
            ]
            e = [x + y for x, y in zip(e, first(c, field), strict=True)]
        return result

    parked = panel(0)
    signal = panel(1)
    return parked, [x - y for x, y in zip(signal, parked, strict=True)]


def record():
    path = loop.RUNS / "manifest.json"
    assert sha256(path.read_bytes()).hexdigest() == loop.MANIFEST
    run = json.loads(path.read_bytes())["runs"][1]
    assert run["level"] == 2
    digest = sha256((loop.RUNS / run["archive"]).read_bytes()).hexdigest()
    assert digest == run["archive_sha256"]
    g, r, e = loop.charts.archive(2)
    c = loop.charts.sphere_chart("observer 0", "registered", g, r, e)
    assert c.areas[1] == 1 and any(0 in c.seams[i] for i in c.curl[1])
    coeff = loop.polynomial(c.curl, c.areas, len(c.seams))
    last = 2 * (len(coeff) - 1)
    base = loop.readbacks(c.curl, c.areas, {1: 1}, [1], last)
    target = [r[0] for r in base]
    inv = loop.check(target, coeff)
    panels = []
    for s in (-1, 0, 1):
        parked, diff = background(c, 1, s, last)
        assert diff == target
        assert bool(parked[1]) == bool(s)
        panels.append(
            dict(
                strength=s,
                background_first=str(parked[1]),
                records=len(diff),
                difference_sha256=sha256(
                    str(list(map(str, diff))).encode()
                ).hexdigest(),
                inverse=str(inv),
                electric_area=str(1 / (1 - inv)),
            )
        )
    assert inv == Q(159, 160)
    return dict(
        release=json.loads(path.read_bytes())["release"],
        manifest=loop.MANIFEST,
        archive=digest,
        faces=len(c.curl),
        survey=panels,
    )


if __name__ == "__main__":
    print(json.dumps(record(), indent=2))
