"""Cross-check the reconstruction against a separate sequence of detector readings."""

from collections import Counter
import math
import numpy as np
import pytest

from ..unison import observer
from ..unison_loom.circuit_work.release import compare
from ..unison_tally.meters import OPEN, OTHER
from ..unison_opposed.wave import align
from . import law, read
from .inverse import Band, obs, solve
from .witness import rank


def release(name, arm):
    sample = law.trial(name, 1, 63192, arm)
    check = law.trial(name, 1, 63192, arm, reverse=True)
    compare(sample, check, hands=True)
    a = observer.delivered(*sample, who=0, corner_bundle=True)
    b = observer.delivered(*check, who=79, corner_bundle=True)
    x = read.read(*a[:2], name, arm)[0]
    assert x == read.read(*b[:2], name, arm)[0]
    return a[0], a[1], x


@pytest.mark.parametrize("name,mass", [("spindle", math.sqrt(3) / 4), ("loom", 0.5)])
def test_conversion(name, mass):
    info, tape, result = release(name, "keep")
    c = result["counts"]
    assert c["born"] == 2 * info["strict_repairs"] > 0
    assert c["strong"] == c["consistent"] > 10
    assert c["whole_ok"] == c["whole_strong"] > 0
    assert c["hit"] == c["issue"] > 5
    assert c["plain"] > 0 and c["turnout"] > 0
    assert c["scalar_miss"] > 0
    est = result["estimate"]
    assert est["largest_lower"] <= mass <= est["smallest_upper"]
    assert est["later"]["match"] and est["later"]["count"] > 1

    # Delete phase, powers, three analyzers and fringe reports.
    # Neither the inverse nor the next transfer should depend on them.
    lab = tape["lab"]
    rows, n, _ = lab.shape
    near, _, _, dist = align(info, lab, law.WIDTH)
    stamps = lab[:, :, -law.WIDTH]
    unit = lab[:, :, OTHER].max(0) - lab[:, :, OPEN].max(0)
    hits = lab[:, :, -law.WIDTH + 3 : -law.WIDTH + 6] * 1.0e-6
    edges = lab[:, :, -3 * law.N :].reshape(rows, n, 3, law.N) * 1.0e-6
    edges[:, :, :, [4, 5, 6, 7, 11, 12, 13, 16]] = 0.0
    counts = Counter()
    reduced = read.measure(edges, hits, near, stamps, unit, counts, dist)
    for k in ("largest_lower", "smallest_upper", "rank"):
        assert est[k] == reduced[k]
    assert counts["consistent"] == 0
    assert counts["travel"] == c["hit"]
    assert counts["issue"] == c["issue"]
    assert counts["hit"] == 0

    for lane, reason in [(0, "two sides"), (9, "two sides"), (15, "two sides")]:
        broken = lab.copy()
        broken[-1, 0, -3 * law.N + lane] += 500000
        with pytest.raises(ArithmeticError, match=reason):
            read.read(info, dict(tape, lab=broken), name, "keep")


def test_erasure():
    _, _, r = release("spindle", "erase")
    c = r["counts"]
    assert c["strong"] > 10
    assert c["consistent"] == 0
    assert c["scalar_tied"] > 0 and c.get("scalar_miss", 0) == 0
    assert c["hit"] < c["issue"]
    assert r["estimate"]["largest_lower"] > r["estimate"]["smallest_upper"]


def test_unobservable_sign(monkeypatch):
    baseline = law.trial("spindle", 1, 63192, "keep")
    original = law.Field.move
    flips = 0

    def alternate(self, pulse):
        nonlocal flips
        i, j, x, q, A, phase = original(self, pulse)
        if q < 0:
            A = -A
            flips += 1
        return i, j, x, q, A, phase

    monkeypatch.setattr(law.Field, "move", alternate)
    changed = law.trial("spindle", 1, 63192, "keep")
    assert flips > 0
    compare(baseline, changed, hands=True)


def test_incomplete():
    for k in ("keep", "erase"):
        sample = law.trial("spindle", 1, 94192, k)
        a = observer.delivered(*sample, who=0, corner_bundle=True)
        assert read.read(*a[:2], "spindle", k)[0] == dict(rows=7)


def test_analyzers_and_antisymmetric_probability():
    rng = np.random.default_rng(515)
    for _ in range(24):
        A = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        a, b = law.intensities(A)
        # Compare with a direct projection of normalized tensor inputs.
        couple = np.kron(A[0], A[1]) / np.sqrt(a * b)
        singlet = np.array([0, 1, -1, 0]) / np.sqrt(2)
        assert law.fraction(A) == pytest.approx(abs(singlet @ couple) ** 2)
        T = np.linalg.qr(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)))[0]
        R = law.rotations(T[None])[0].reshape(3, 3)
        f, h = law.intensities(T @ A)
        x = R @ np.array([*law.spin(A), a - b])
        assert x == pytest.approx([*law.spin(T @ A), f - h])
        assert np.linalg.det(R) == pytest.approx(1)
        assert (f + h) ** 2 - x @ x == pytest.approx(4 * abs(np.linalg.det(A)) ** 2)


def test_interval_inverse_and_plane_control():
    v = [0.6, -0.5, 0.2, 0.4]
    a = np.eye(4)
    rows = [[obs(x) for x in r] for r in np.column_stack([a, v])]
    assert all(x.admits(y) for x, y in zip(solve(rows), v))
    assert solve(rows[:3] + [rows[1]]) is None
    # Invertible at the center, but the measured family includes a singular matrix.
    rows[-1][-2] = obs(0.0000001)
    assert solve(rows) is None
    pair = (0, 1)
    marks = np.arange(12)[:, None]
    points = []
    for i, p in enumerate([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0], [0, 0, 1]]):
        points.append((2 * i + 1, 2 * i + 3, np.array([obs(x) for x in p])))
    assert rank({pair: points[:4]}, marks) is None
    det = rank({pair: points}, marks)["determinant"]
    assert not Band(*det).admits(0)
