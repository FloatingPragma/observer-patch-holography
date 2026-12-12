"""Test the sky directions determined by the three lowest nonconstant electric modes."""

import argparse
from collections import Counter
import json
from math import pi

import numpy as np
from scipy import sparse

from . import read

PATH = read.HERE / "sky.json"


def corners(c, g):
    """Recover oriented corner labels including both copies at every omitted contact."""
    slots = {(a, int(b)): s for a, row in enumerate(g) for s, b in enumerate(row)}
    lab = np.full(g.shape, -1, dtype=int)
    pending = []
    for (a, b), sides in zip(c.seams, c.sides, strict=True):
        for j, t in sides:
            u, v = (a, b) if t > 0 else (b, a)
            pending.append((u, slots[u, v], j))
    while pending:
        a, s, j = pending.pop()
        if lab[a, s] >= 0:
            assert lab[a, s] == j
            continue
        lab[a, s] = j
        b = int(g[a, s])
        t = slots[b, a]
        pending.append((b, (t + 1) % 3, j))
        if (min(a, b), max(a, b)) not in c.index:
            pending.append((b, t, j))
    assert np.min(lab) >= 0
    edges = Counter(
        (int(u), int(v)) for tri in lab for u, v in zip(tri, np.roll(tri, -1))
    )
    assert all(n == edges[v, u] for (u, v), n in edges.items())
    return lab


def ray_degree(n, lab):
    """Count signed preimages of a generic integer ray using integer arithmetic."""
    vectors = np.rint(n * 10**8).astype(np.int64).tolist()
    ray = [1, 2, 3]

    def det(a, b, c):
        return (
            a[0] * (b[1] * c[2] - b[2] * c[1])
            + a[1] * (b[2] * c[0] - b[0] * c[2])
            + a[2] * (b[0] * c[1] - b[1] * c[0])
        )

    degree = 0
    for tri in lab:
        a, b, c = (vectors[i] for i in tri)
        d = det(a, b, c)
        minors = (det(ray, b, c), det(a, ray, c), det(a, b, ray))
        if not d:
            assert len(set(tri)) < 3
            assert any(minors) or any(a[k] != (k + 1) * a[0] for k in (1, 2))
            continue
        assert all(minors)
        if all(t * d > 0 for t in minors):
            degree += 1 if d > 0 else -1
    return abs(degree)


def inspect(n, lab):
    """Minor spherical triangles in the native order. A global reflection is arbitrary."""
    a, b, c = np.moveaxis(n[lab], 1, 0)
    repeated = (
        (lab[:, 0] == lab[:, 1]) | (lab[:, 1] == lab[:, 2]) | (lab[:, 2] == lab[:, 0])
    )

    def dot(x, y):
        return (x * y).sum(axis=1)

    dots = np.stack([dot(a, b), dot(b, c), dot(c, a)])
    det = dot(a, np.cross(b, c))
    den = 1 + dots.sum(axis=0)
    assert den.min() > 0 and dots.min() > 0
    angle = 2 * np.arctan2(det, den)
    angle[repeated] = 0
    live = (~repeated) & (abs(angle) > 1e-12)
    total = angle.sum()
    degree = abs(total) / (4 * pi)
    assert abs(degree - round(degree)) < 1e-8
    count = ray_degree(n, lab)
    assert count == round(degree)
    positive = int(np.count_nonzero(live & (angle > 0)))
    negative = int(np.count_nonzero(live & (angle < 0)))
    return dict(
        degree=count,
        minority_owners=np.flatnonzero(live & (angle * total < 0)) if count else [],
        minimum_abs_det=abs(det[live]).min(),
        absolute_degree_sum=degree,
        unsigned_area_over_4pi=abs(angle).sum() / (4 * pi),
        active=int(live.sum()),
        flipped=min(positive, negative),
        repeated=int(repeated.sum()),
        other_degenerate=int((~live & ~repeated).sum()),
        smallest_active_angle=abs(angle[live]).min(),
        largest_angle=abs(angle).max(),
        minimum_edge_cos=dots.min(),
    )


def survey(level, kind):
    c, g, s, _ = read.source.sphere(level, kind)
    lab = corners(c, g)
    data = np.hstack(
        [
            read.launch(s, list(range(i, min(i + 128, c.faces))), 2, 1 / 3)
            for i in range(0, c.faces, 128)
        ]
    )
    d = read.calibrate(s.curl, *data)
    w = (1 / d).sum()
    root = sparse.diags(np.sqrt(d))
    z = root @ (s.curl.T @ s.curl) @ root
    ev, u = sparse.linalg.eigsh(
        z, k=5, sigma=-1e-6, v0=np.random.default_rng(0).standard_normal(c.faces)
    )
    assert abs(ev[0]) < 1e-12 and ev[1] > 0 and ev[4] > ev[3]
    assert np.linalg.norm(z @ u - u * ev) < 1e-10
    np.testing.assert_allclose(u.T @ u, np.eye(5), atol=1e-10)
    f = u[:, 1:4] * np.sqrt(w * d[:, None] / 3)
    norms = np.linalg.norm(f, axis=1)
    assert norms.min() > 0
    n = f / norms[:, None]
    result = inspect(n, lab)
    # A folded sky keeps every vector norm and covers only one hemisphere.
    normal = n[0]
    folded = n - 2 * np.minimum(n @ normal, 0)[:, None] * normal
    control = inspect(folded, lab)
    np.testing.assert_allclose(1 / d, 3 * np.bincount(lab.ravel()), rtol=1e-11)
    weight = 1 / (d * w)
    np.testing.assert_allclose(f.T @ (weight[:, None] * f), np.eye(3) / 3, atol=1e-10)
    np.testing.assert_allclose(weight @ f, 0, atol=1e-9)
    return dict(
        chart=s.name,
        owners=len(g),
        faces=c.faces,
        weight=w,
        lines=ev[1:],
        min_norm=norms.min(),
        max_norm=norms.max(),
        rms_norm_error=np.sqrt(weight @ ((norms - 1) ** 2)),
        max_norm_error=abs(norms - 1).max(),
        sky=result,
        folded=control,
    )


def measure():
    return read.portable(
        dict(
            **read.checks(),
            panels=[
                survey(level, kind)
                for level in (3, 4)
                for kind in ("registered", "full")
            ],
        )
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--create", action="store_true")
    record = measure()
    if p.parse_args().create:
        with PATH.open("x") as f:
            f.write(json.dumps(record, indent=2) + "\n")
    read.check(json.loads(PATH.read_bytes()), record)
    print([(s["chart"], s["sky"]["degree"]) for s in record["panels"]])
