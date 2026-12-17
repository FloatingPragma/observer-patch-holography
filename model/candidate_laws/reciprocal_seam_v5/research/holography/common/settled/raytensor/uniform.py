"""Six unmarked analyzer words for a continuum of receiving directions."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product
from math import asin, sqrt

import numpy as np
from scipy.spatial import ConvexHull

from ..scatter import path, phase
from . import blind_gate, panel

SEEDS = (
    (9, 1, 13, 2, 1),
    (1, 1, 15, 5, 2),
    (5, 1, 15, 2, 1),
    (7, 3, 14, 1, 1),
    (3, 3, 15, 3, 2),
    (5, 5, 14, 3, 1),
)
LENGTH = F(122, 125)
MAX = F(43, 50)
P = F(7, 32)
PILOT_AXES = panel.sky.PAULI


def vector(seed):
    a, b, c, _, _ = seed
    return (2 * a * c, 2 * b * c, 256 - 2 * (a * a + b * b))


AXES = np.array(
    sorted(
        {
            tuple(i * j for i, j in zip(p, sign, strict=True))
            for row in SEEDS
            for p in permutations(vector(row))
            for sign in product((-1, 1), repeat=3)
        }
    )
)


def logical(seed):
    assert sum(i * i for i in seed) == 256
    high = np.einsum("i,ijk->jk", seed[:3], PILOT_AXES)
    low = np.einsum("i,ijk->jk", seed[3:], PILOT_AXES[:2])
    return (np.kron(high, PILOT_AXES[2]) + np.kron(np.eye(2), low)) / 16


def compile_word(seed):
    """Gaussian dyadic column reduction. Each recorded elementary step is a native move."""
    m = logical(seed)
    assert np.array_equal(m @ m, np.eye(4))
    seq = ()
    for j in range(4):
        for _ in range(128):
            v = m[:, j].copy()
            while not np.array_equal(v, np.rint(v)):
                v *= 1 + 1j
            odd = [i for i, z in enumerate(v) if int(z.real + z.imag) % 2]
            if len(odd) == 1:
                break
            assert len(odd) % 2 == 0
            for a, b in zip(odd[::2], odd[1::2], strict=True):
                if int(v[a].real - v[b].real) % 2 == 0:
                    m[b] *= -1j
                    seq += path.phase(b)
                m[[a, b]] = path.QUARTER @ m[[a, b]]
                seq += path.move(a, b)
        nz = np.flatnonzero(m[:, j])
        assert len(nz) == 1
        k = int(nz[0])
        if j != k:
            m[[k, j]] = m[[j, k]]
            seq += path.move(j, k) * 2
        z = (1, 1j, -1, -1j).index(m[j, j])
        m[j] *= (-1j) ** z
        seq += path.phase(j) * z
    assert np.array_equal(m, np.eye(4))
    return seq


def hardware():
    panel.native()
    group, low, _ = blind_gate.axes()
    spins = np.array([np.kron(p, np.eye(2)) for p in PILOT_AXES])
    book = {}
    for seed in SEEDS:
        seq = compile_word(seed)
        op = phase.raw(seq) @ path.BASIS
        want = path.BASIS @ logical(seed)
        overlap = np.vdot(want, op) / 4
        np.testing.assert_allclose(abs(overlap), 1, atol=2e-12, rtol=0)
        np.testing.assert_allclose(op, want * overlap, atol=2e-12, rtol=0)
        obs = []
        for flip in low:
            out = phase.raw(flip + seq) @ path.BASIS
            obs.append(out.conj().T @ np.diag([1] * 4 + [-1] * 4) @ out)
        np.testing.assert_allclose(
            np.mean(obs, axis=0),
            np.einsum("i,ijk->jk", vector(seed), spins) / 256,
            atol=2e-12,
            rtol=0,
        )
        for key, prog in group.items():
            for sense in [1, -1]:
                axis = tuple(
                    sense * np.array(vector(seed)) @ np.array(key).reshape(3, 3)
                )
                book.setdefault(axis, (prog, seq, sense))
    assert sorted(book) == list(map(tuple, AXES))
    return low, tuple(book[tuple(axis)] for axis in AXES)


def certify():
    """Exact polar vertices in one symmetry chamber and exact variance margin."""
    normals = [sorted(map(abs, vector(s)), reverse=True) for s in SEEDS] + [
        [-1, 1, 0],
        [0, -1, 1],
        [0, 0, -1],
    ]
    a = np.array(normals, dtype=np.int64)
    rhs = np.array([256] * len(SEEDS) + [0] * 3, dtype=np.int64)
    norms = set()
    for i, j, k in combinations(range(len(rhs)), 3):
        col = np.cross(a[j], a[k])
        det = int(a[i] @ col)
        if not det:
            continue
        point = (
            rhs[i] * col + rhs[j] * np.cross(a[k], a[i]) + rhs[k] * np.cross(a[i], a[j])
        )
        if det < 0:
            point, det = -point, -det
        if (a @ point <= det * rhs).all():
            norms.add(sum(F(int(x), det) ** 2 for x in point))
    bound = max(norms)
    assert bound * LENGTH**2 < 1
    k = LENGTH**2
    t = MAX**2
    b, c = (4 - t) * k + 2 * t + 1, (4 - t) * k + 6 * t - 3
    assert (4 - t) * k > 1 + 2 * t
    assert b * c - 36 * t * k > F(1, 100)
    assert (2 - k) * c + (6 - k) * b - 36 * k < 0
    return bound


@cache
def faces():
    # Floating implementation of the convex selection. certify() uses exact integers.
    hull = ConvexHull(AXES)
    return hull.simplices, np.linalg.inv(AXES[hull.simplices].transpose(0, 2, 1) / 256)


def selector(direction):
    """Mixture of at most three table entries plus a fair independent answer."""
    vertices, inv = faces()
    weights = inv @ (float(LENGTH) * direction)
    mask = np.flatnonzero(
        (weights.min(axis=1) >= -1e-12) & (weights.sum(axis=1) <= 1 + 1e-12)
    )
    row = mask[0]
    probs = np.maximum(0, weights[row])
    assert (
        max(abs(probs @ AXES[vertices[row]] / 256 - float(LENGTH) * direction)) < 3e-12
    )
    return vertices[row], probs


def menu(y):
    r = np.linalg.norm(y)
    if r > float(MAX) + 1e-14:
        raise ValueError("receiver radius exceeds certified range")
    t = r * r
    e = np.asarray(y) / r if r > 0 else np.array([1.0, 0, 0])
    f = np.cross(e, np.eye(3)[np.argmin(abs(e))])
    f = f / np.linalg.norm(f)
    k = float(LENGTH)
    h = (4 - t + (2 * t + 1) / k**2) / 2
    m = 3 * r / (k * h)
    b = (2 * (1 - t) / (h * k**2)) / (1 - m * m)
    assert 0 <= b <= 1 and 0 <= m < 1 and 0 < h <= 4 - t
    result = [((4 - t - h) / 4, e, -e)]
    for sense in [1, -1]:
        result.append((h * (1 - b) * (1 + sense * m) / 8, sense * e, sense * e))
    for axis in [f, np.cross(e, f)]:
        z = sqrt(1 - m * m) * axis
        result.append((h * b / 8, m * e + z, m * e - z))
    return result


def accept(y, sign, rng):
    """sign(index) asks a fresh hidden copy using the indexed hardware analyzer."""

    def draw(direction):
        keys, weights = selector(direction)
        t = rng.random()
        for key, p in zip(keys, weights, strict=True):
            if t < p:
                return sign(int(key))
            t -= p
        return rng.choice([-1, 1])

    ticket = rng.random()
    for weight, a, b in menu(y):
        if ticket < weight:
            u, v = draw(a), draw(b)
            return u == v == 1
        ticket -= weight
    return False


def gate(y, hidden):
    """Conditional acceptance via completed mixtures, for verification only."""

    def plus(axis):
        keys, weights = selector(axis)
        return (1 + hidden @ (weights @ AXES[keys] / 256)) / 2

    return sum(w * plus(i) * plus(j) for w, i, j in menu(y))


def ticket(y, centre, radius):
    """Threshold 16 W for a cap wholly in the receiver domain. radius is sin(aperture)."""
    if not 0 < radius <= 32 / 257:
        raise ValueError("ticket would saturate")
    if asin(np.linalg.norm(centre)) + asin(radius) > asin(float(MAX)) + 1e-14:
        raise ValueError("cap exceeds receiver domain")
    dot = centre @ y + sqrt((1 - centre @ centre) * (1 - y @ y))
    return min(1, 16 * max(0, dot - sqrt(1 - radius**2)) / radius)


def volume(centre, radius):
    """Integrate the positive thinning rule against the uniform receiver measure."""
    v, w, _ = panel.design()
    s = sqrt(1 - centre @ centre)
    basis = np.c_[np.eye(3) - np.outer(centre, centre) / (1 + s), -centre]
    dirs = np.vstack([basis, -basis])
    z = np.r_[centre, s]
    angles, weights = np.polynomial.legendre.leggauss(10)
    a = asin(radius)
    total = np.zeros(len(w))
    for t, dt in zip((1 + angles) * a / 2, weights * a / 2, strict=True):
        # Uniform Euclidean measure is 3 s sin²(t) dt dOmega/(4 pi).
        for q in np.cos(t) * z + np.sin(t) * dirs:
            y = q[:3]
            total += (
                dt
                * np.sin(t) ** 2
                * q[3]
                / 2
                * ticket(y, centre, radius)
                * gate(y, v)
                * w
                / float(P)
            )
    return total


def reading():
    v, w, _ = panel.design()
    setting = panel.settings()[-1]
    b = panel.observe(setting, False)[1] / float(setting.gain)
    f = (v @ b) ** 2
    source = w @ f - f
    values = []
    radius = 32 / 257
    for centre in [np.zeros(3), np.array([0.5, 0.5, 0.0])]:
        obs = volume(centre, radius) @ source
        expected = (
            4
            / 35
            * sqrt((1 - radius**2) * (1 - centre @ centre))
            * radius**4
            * ((b @ b) / 6 - (b @ centre) ** 2)
        )
        assert abs(obs - expected) < 2e-16
        values.append(float(obs))
    return values


def run():
    low, programs = hardware()
    bound = certify()
    v, w, _ = panel.design()
    rng = np.random.default_rng(202612171447)
    u = rng.normal(size=(256, 3))
    u = u / np.linalg.norm(u, axis=1)[:, None]
    y = np.vstack(
        [u * float(MAX), u * rng.uniform(0, float(MAX), size=(len(u), 1)), np.zeros(3)]
    )
    accepted = np.stack([gate(x, v) for x in y]) * w / float(P)
    np.testing.assert_allclose(accepted, panel.transition(y, v, w), atol=3e-13, rtol=0)
    return {
        "manifest": panel.sky.registration()["manifest"],
        "settings": len(AXES),
        "polar_squared": str(bound),
        "inradius": 1 / sqrt(float(bound)),
        "max_visits": max(len(a) + len(b) for a, b, _ in programs) + max(map(len, low)),
        "admission": str(P),
        "rows": len(y),
        "centre_and_displaced": reading(),
    }


if __name__ == "__main__":
    print(run())
