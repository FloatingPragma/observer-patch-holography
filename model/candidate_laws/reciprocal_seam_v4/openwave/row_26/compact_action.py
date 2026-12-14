"""Two flux impulses, three nested registers, and an exact-rank test.

Replay and tests share this file. Integers verify the proposed diagonalizations.
"""

from decimal import Decimal, localcontext
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, eigh, helmert
from scipy.sparse import csr_matrix

from . import flux_pair as f
from ....reciprocal_seam.openwave.experiments.loop_caps.pulses import W, harmonics

OUT = Path(__file__).with_suffix(".json")
POWERS = [[1, 0], [0, 1], [1, 1], [1, -1]]
BASE = 10**15
GRID = 10**20
N = 780


def gap(lap, a):
    """a is six times area. Exclude all nonzero eigenvalues at or below .06."""
    assert a.sum() == 3840 and a.max() == 71 and a.min() == 5
    assert np.all(lap.diagonal() <= a) and np.max(abs(lap).sum(1)) <= 142
    scale = 10**7
    z = np.linalg.inv(6 * lap / a[:, None] + a[None, :] / 3840)
    z = np.rint(z * scale).astype(np.int64)
    assert abs(z).sum(1).max() <= 15 * scale
    err = 6 * (lap @ z) * 3840 + a[:, None] * (a @ z) - np.diag(a) * 3840 * scale
    assert np.all(100 * abs(err).sum(1) < a * 3840 * scale)


def recover(lap, a, ids):
    """Exact fixed-point free steps. Measure the response to each unit launch."""
    gap(lap, a)
    C = csr_matrix(lap)
    k = a[:, None]

    def advance(x, y):
        hi, lo = x
        assert np.abs(hi).max() <= 8 * BASE
        t = 6 * k * hi - 2 * (C @ hi)
        u, r = np.divmod(t, 3 * k)
        s = (r * BASE + 6 * k * lo - 2 * (C @ lo)) // (3 * k) - y[1]
        carry, low = np.divmod(s, BASE)
        return u + carry - y[0], low

    w = harmonics(N)
    assert sum(map(abs, w)) < 100 * W
    error = Q(31, 3) * Q(15, 16) ** (N + 1) + Q(N + 1, W)
    drift = Q(28 * (2 * N) * (2 * N + 1), 2 * BASE**2)
    assert 4 * error + 100 * drift < Q(1, 10**19)
    # Two neighbouring layers are sufficient for B H.
    first = np.flatnonzero(np.any(lap[ids], axis=0))
    halo = np.flatnonzero(np.any(lap[first], axis=0))
    start = np.zeros((len(k), len(ids)), np.int64)
    start[ids, np.arange(len(ids))] = BASE
    x = y = (start, np.zeros_like(start))

    def sample(z):
        return z[0][halo].astype(object) * BASE + z[1][halo].astype(object)

    h = 2 * w[0] * sample(x)
    for weight in w[1:]:
        for _ in range(2):
            x, y = advance(x, y), x
        h += weight * (sample(x) + sample(y))
    den = 2 * W * BASE**2
    # H up to a constant mode. Both readings annihilate that mode.
    X = 6 * h[np.searchsorted(halo, ids)] // a[None, ids].astype(object)
    X = X - X[:1] - X[:, :1] + X[0, 0]
    L = lap[np.ix_(first, halo)].astype(object) @ h
    Y = L[np.searchsorted(first, ids)] - lap[np.ix_(ids, first)].astype(object) @ (
        L // (6 * k[first].astype(object))
    )

    def sym(m):
        return ((m + m.T) * GRID + 2 * den) // (4 * den)

    return sym(X)[1:, 1:], sym(Y)


def interval(X, Y, d):
    """Integral of the squared resolvent projections over the full cap fluxes."""
    n = len(Y)
    J = np.eye(n, dtype=int)[1:]
    J[:, 0] = -1
    M = block_diag(Y, X)
    B = np.zeros_like(M)
    B[n:, :n] = J.astype(object) * (GRID // 2)
    B[:n, n:] = B[n:, :n].T
    val, u = eigh(np.array(B, float) / float(GRID), np.array(M, float) / float(GRID))
    a = 10**14
    U = np.rint(u * a).astype(np.int64).astype(object)
    lam = np.rint(val * a).astype(np.int64).astype(object)

    def norm(z):
        return int(abs(z).sum(axis=1).max())

    e = norm(U.T @ M @ U - np.eye(2 * n - 1, dtype=object) * (a * a * GRID))
    e += norm(U.T @ B @ U - np.diag(lam) * a * GRID)
    # Allow 10^-16 per covariance entry.
    e += norm(U.T) * norm(U) * (2 * n - 1) * (GRID // 10**16)
    floor = a - max(abs(lam))
    assert floor > 0 and Q(e, a * GRID * floor) < Q(1, 100000)

    def kernel(t):
        if not t:
            return Q(1)
        with localcontext() as ctx:
            ctx.prec = 48
            return Q((Decimal(a + t) / Decimal(a)).ln()) * Q(a, t)

    integrals = list(map(kernel, lam))
    rows = []
    for line in d.T @ U[:n]:
        value = sum(
            Q(x * x, 2 * a * a) * q for x, q in zip(line, integrals, strict=True)
        )
        z = round(value * 10**6)
        assert 0 < value < 10
        assert abs(value - Q(z, 10**6)) + value / 99999 + Q(1, 10**25) < Q(11, 100000)
        rows.append(z)
    return rows


def prove(mat, budget):
    """All entries are integers in millionths, including the allowed perturbation."""
    s = np.array(mat, dtype=object)
    D = np.rint(np.linalg.inv(np.array(mat, float)) * 10**12).astype(np.int64)
    r = np.eye(3, dtype=object) * 10**12 - D @ s
    bound = int(abs(r).sum(1).max()) + 3 * budget * int(abs(D).sum(1).max())
    assert bound < 10**12
    return dict(
        inverse_millionths=D.tolist(), bound_numerator=bound, budget_millionths=budget
    )


def read():
    src, g, r, *_ = f.cm.chart_data()
    raw = f.OUT.read_bytes()
    rec = json.loads(raw)
    assert src["manifest_sha256"] == rec["manifest_sha256"]
    sets = [i["faces"] for i in rec["caps"][1:]] + [
        [7, 24, 33, 37, 38, 39, 40, 41, 46, 47, 49, 127, 128]
    ]
    ids = np.array(sets[-1])
    curl = g["curl"]
    chart, _, _, source = f.cm.sf.sphere_input.build(False)
    assert src == source
    assert np.all(np.isin(curl, [-1, 0, 1]))
    areas = np.rint(g["area"] * 6).astype(np.int64)
    assert areas.tolist() == [a * 6 for a in chart.areas]
    lap = (curl.T @ curl).astype(np.int64)
    X, Y = recover(lap, areas, ids)
    amps = curl[f.SEAMS].T.astype(int) @ np.array(POWERS).T
    slopes = []
    for faces, angle in zip(sets, [0.30, 0.35, 0.37], strict=True):
        assert np.flatnonzero(r < angle).tolist() == faces
        assert np.abs(r - angle).min() > 1e-5
        assert set(np.flatnonzero(np.any(amps, axis=1))) <= set(faces)
        idx = np.searchsorted(ids, faces)
        assert idx[0] == 0
        j = idx[1:] - 1
        slopes.append(
            interval(X[np.ix_(j, j)], Y[np.ix_(idx, idx)], amps[faces].astype(object))
        )
    x = [[a, c, d] for a, b, c, d in slopes]
    moments = [[a, b, (c - d) // 2] for a, b, c, d in slopes]
    return dict(
        source=src,
        flux_pair_sha256=sha256(raw).hexdigest(),
        faces=sets,
        impulses=POWERS,
        slopes_millionths=slopes,
        rank_x_same_opposite=prove(x, 4110),
        moments_millionths=moments,
        rank_moments=prove(moments, 2111),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))


def test_rank_and_control():
    d = json.loads(OUT.read_bytes())
    assert read() == d
    for key in ("rank_x_same_opposite", "rank_moments"):
        assert d[key]["bound_numerator"] < 96 * 10**10
    # A cancellation control. Retain dipole intensities, erase only relative sign.
    s = np.array(d["slopes_millionths"], dtype=np.int64)
    t = np.column_stack((s[:, 0], s[:, 2] + s[:, 3], s[:, 2] + s[:, 3]))
    assert not np.any(t @ [0, 1, -1])
    assert np.all(np.sign(s[:, 2] - s[:, 3]) == [1, 1, -1])
    # A common arbitrary signed two-moment kernel loses one direction.
    a = np.array([[1, -7], [3, 9], [7, -2]])
    b = np.array([[0, 1, -7], [1, -3, 2]])
    assert not np.any((a @ b) @ np.cross(b[0], b[1]))


def test_direct_gaussian_entropy():
    from .test_cap_mix import entropy

    # No filtered histories. Different diagonalization, conditional entropy
    # before and after independent Gaussian noise along each selected ray.
    d = json.loads(OUT.read_text())
    _, g, *_ = f.cm.chart_data()
    h = 1e-8
    for ids, row in zip(d["faces"], d["slopes_millionths"], strict=True):
        n = len(ids)
        m = f.cm.cap(g, ids)
        v = m @ m.T / 2
        flux = helmert(n) @ g["curl"][f.SEAMS][:, ids].T
        for column, value in zip(POWERS, row, strict=True):
            vec = np.r_[np.zeros(n - 1), flux @ column, 0]
            change = np.outer(vec, vec)
            ref, x, y, z = [entropy(v + i * h * change) for i in range(4)]
            direct = (18 * x - 9 * y + 2 * z - 11 * ref) / (6 * h)
            assert abs(direct - value * 1e-6) < 0.0001
