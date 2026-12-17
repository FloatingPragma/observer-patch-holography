"""Compare two fixed lifts using the same spatial projection for both releases."""

import json
from fractions import Fraction

import numpy as np

from . import field_extra as bend
from . import field_span as star


def coefficients(d):
    # Coefficients of h in det([h; d]). For h[0]=1 this is det(P_h d).
    result = []
    for i in range(4):
        x, y, z = np.delete(d, i, axis=1)
        result.append((-1) ** i * int(np.cross(x, y) @ z))
    return np.array(result)


def test_joint_displacement_span():
    world = bend.a.ldc(bend.registration())
    names = [bend.a.BASE + k for k in bend.PATH]
    assert star.registration()
    _, views = star.frames.frames()
    for j, (_, _, other) in enumerate(views):
        assert all(np.array_equal(world["views"][j][k], other[k]) for k in star.NAMES)
    for middle in (2, 4):
        coords = {
            k: np.array(point)[[0, 1, middle, 3]] for k, _, _, _, point in world["rows"]
        }
        s = np.array([coords[k] for k in star.NAMES])
        b = np.array([coords[k] for k in names])
        assert s[0].tolist() == [0] * 4 and b[0].tolist() == [0, 0, 2, 2]
        a = coefficients(s[1:] - s[0])
        c = coefficients(b[1:] - b[0])
        assert a.tolist() == [4, -4, -4, -4]
        assert c.tolist() == [4, 4, 4, -4]
        assert int(a @ (b[0] - s[0])) == -16
        # Both controls keep four distinct positions in each panel, even when flat.
        for h, flat in (([1, 1, 1, 3], b), ([3, 1, 1, 1], s)):
            for pts in (s, b):
                v = h[0] * pts - pts[:, 0, None] * h
                assert len(set(map(tuple, v))) == 4
                if pts is flat:
                    assert coefficients(pts[1:] - pts[0]) @ h == 0
                    assert (
                        np.all(v[:, 1] + v[:, 2] == v[:, 3])
                        if flat is b
                        else np.all(v[:, 1:].sum(axis=1) == 0)
                    )


def test_positive_direction_uses_only_a_local_count_and_three_coordinates():
    w = bend.a.ldc(bend.registration())
    full = json.loads((star.frames.stream.HERE / "glue.json").read_bytes())
    assert full["joined_sha256"] == bend.a.assess.HASH
    assert full["manifest_sha256"] == w["manifest"]
    assert full["common_extrema"] == 7 * full["origins"] == 1069414080
    for middle in (2, 4):
        axes = [0, 1, middle, 3]
        anchors = np.asarray(w["anchors"])[:, axes]
        for _, _, counts, _, point in w["rows"]:
            for j, y in enumerate(np.array(point)[axes] - anchors):
                t = counts[j]
                assert max(abs(y)) == t
                assert max(y) == t if j < 4 else min(y) == -t
                for h in ([1, 1, 1, 1], [1, 1, 2, 1], [1, 1, 1, 3], [3, 1, 1, 1]):
                    # v holds h[0] times the displayed triple and a leading zero.
                    v = h[0] * y - np.array(h) * y[0]
                    signed = t if j < 4 else -t
                    bounds = [
                        Fraction(int(signed * h[0] - u), a)
                        for u, a in zip(v, h, strict=True)
                    ]
                    base = (min if j < 4 else max)(bounds)
                    assert base.denominator == 1
                    recovered = v + np.array(h) * base.numerator
                    assert np.array_equal(recovered, h[0] * y)
                    lifted = recovered + h[0] * anchors[j]
                    predicted = abs(lifted - h[0] * anchors).max(axis=1)
                    assert np.array_equal(predicted, h[0] * np.array(counts))
