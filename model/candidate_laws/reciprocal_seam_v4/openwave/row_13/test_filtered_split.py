"""Verify the binomial preparation and age-independent detector projections."""

import json
from math import comb
from pathlib import Path

import numpy as np

from ...runner import check
from . import filtered_split as f


def test_registered_banks():
    result = f.read()
    check(result, json.loads(Path(f.__file__).with_suffix(".json").read_bytes()))
    p = result["pass_range"]
    assert 0.930 < p[0] < p[1] < 0.982
    assert result["original_overlap"] < 2e-9
    f.p.verify(np.array(result["pass_probes"]), False, 930000)
    assert result["worst"]["return_after_even"]["rate"] < 0.302
    for key, record in result["worst"].items():
        f.p.verify(np.array(record["probes"]), f.p.LIMITS[key][0], f.LIMITS[key])

    fourth = result["fourth"]
    assert fourth["original_overlap"] < 2.4e-9
    f.p.verify(np.array(fourth["pass_probes"]), False, 980000)
    for key, record in fourth["worst"].items():
        f.p.verify(np.array(record["probes"]), f.p.LIMITS[key][0], f.FOURTH[key])


def test_direct_four_arms():
    data, launch = f.p.layout()
    frame = f.p.prepare(data, launch)[0]
    actual = f.filter_frame(data, frame)
    # Rebuild the polynomial on direct delay arms and use SVD for its polar part.
    step = f.p.advance(data)
    v = frame.copy()
    y = v / 8
    for shift in (1, 2, 3):
        for n in range(4):
            step(v, n)
        y += comb(3, shift) * np.exp(1j * 1.82 * shift) * v / 8
    a, s, b = np.linalg.svd(y, full_matrices=False)
    assert min(s) ** 2 > 0.930
    np.testing.assert_allclose(actual, a @ b, rtol=0, atol=1e-13)
    v = actual.copy()
    for n in range(4):
        step(v, n)
    z = (actual + np.exp(1j * 1.82) * v) / 2
    q, s, r = np.linalg.svd(z, full_matrices=False)
    assert min(s) ** 2 > 0.98
    np.testing.assert_allclose(f.fourth_frame(data, actual), q @ r, atol=1e-13, rtol=0)
    matching_mixture(data, actual, v, step)
    # With a retained which-delay mark no interference survives. All four
    # free-flight branches have unit norm for every input.
    assert sum(comb(3, j) ** 2 for j in range(4)) / 64 == 5 / 16
    # Check the all-even effect via a separate rank-one colour projection at
    # the count which limits the fixed return on this preparation.
    signs, _ = f.p.e.projection()
    q = sum(np.eye(5) - signs[i] for i in (0, 2, 4))
    levels, vectors = np.linalg.eigh(q)
    assert abs(levels[0]) < 1e-13 and levels[1] > 1
    t = vectors[:, 0]
    v = actual.copy()
    for n in range(77):
        step(v, n)
    m = (t @ actual.reshape(-1, 5, 6)).conj().T @ (t @ v.reshape(-1, 5, 6))
    assert 0.301 < np.linalg.svd(m, compute_uv=False)[-1] ** 2 < 0.302


def matching_mixture(data, frame, moved, step):
    """A shifted split return inside the triangle of three free returns."""
    from . import whole_release as w

    allowed = w.divisions(data[0]).any(axis=1)
    joint = w.score(data, allowed, origin=1)
    _, probe = w.eigsh(
        (joint + joint.conj().T) / 2,
        k=1,
        which="LA",
        tol=1e-10,
        v0=np.ones(joint.shape[0]),
    )
    start = w.columns(data, allowed) @ probe
    delayed = start.copy()
    for n in range(1, 5):
        step(delayed, n)
    z = np.exp(1j * f.ANGLE) * np.vdot(start, delayed) / np.vdot(start, start)
    assert abs(z - (0.960605833 - 0.005651288j)) < 1e-7
    v = frame.conj().T @ moved
    points = []
    for angle, j in [(1.8202, 0), (1.8206, 0), (1.82, -1)]:
        u = np.exp(1j * angle) * v
        _, vectors = np.linalg.eigh((u + u.conj().T) / 2)
        a = vectors[:, j]
        points.append(np.exp(1j * f.ANGLE) * np.vdot(a, v @ a))
    diff = np.array(points) - z
    weights = np.linalg.solve([diff.real, diff.imag, [1, 1, 1]], [0, 0, 1])
    assert min(weights) > 0.0016 and abs(weights @ diff) < 1e-14
    # Origin strictly inside, including an open disk. A common error ball
    # on vertices and rival must cost less than half the least edge distance.
    edges = np.roll(diff, -1) - diff
    heights = np.imag(np.conj(diff) * edges) / abs(edges)
    assert np.all(heights > 5e-5) or np.all(heights < -5e-5)
