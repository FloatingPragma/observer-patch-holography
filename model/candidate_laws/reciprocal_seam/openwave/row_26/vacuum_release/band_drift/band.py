"""Cold packets in the lower part of the vacuum-projected exchange spectrum."""

import networkx as nx
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from ..boundary import HEIGHT, KAPPA
from ..cone.histogram import surveyed
from .static import BALANCE

ELL = HEIGHT / 3
# Tag, electric difference in thirds and absolute load difference from upper.
TAGS = (("colour", 1, 0), ("lower", -3, 0), ("double", -3, 1), ("vacancy", 0, 1))


def develop(s):
    """Develop three sectors. No electrical information enters this ruler."""
    p, q, r = s.poles

    def dist(v):
        return nx.single_source_shortest_path_length(s.dual, v)

    dq, dr = dist(q), dist(r)
    pent = [f for f in s.dual if s.dual.degree(f) == 5 and s.dp[f] == s.k]
    (left,) = [f for f in pent if dq[f] == s.k and f != r]
    (right,) = [f for f in pent if dr[f] == s.k and f != q]
    faces = {}
    for a, b, k in [(dq, dr, 0), (dist(left), dq, 1), (dr, dist(right), -1)]:
        for f, n in s.dp.items():
            if n + a[f] + b[f] != 2 * s.k:
                continue
            x, y = (a[f] - b[f]) / 2, HEIGHT * n
            if k:
                x, y = x / 2 - k * HEIGHT * y, y / 2 + k * HEIGHT * x
            assert np.allclose(faces.setdefault(f, (x, y)), (x, y))
    assert faces[p] == (0, 0)
    pos = np.full((len(s.g), 2), np.nan)
    for i, ring in s.faces.items():
        if ring <= faces.keys():
            pos[i] = np.mean([faces[f] for f in ring], axis=0)
    pos[:, 0] = np.rint(2 * pos[:, 0]) / 2
    pos[:, 1] = np.rint(pos[:, 1] / ELL) * ELL
    ruler = np.asarray([v for _, v in sorted(surveyed(s).items())]) * ELL
    ok = np.isfinite(pos[:, 1])
    assert np.allclose(pos[ok, 1], ruler[ok])
    return pos, ruler


def costs(vac):
    # M is positive on radiation and P removes the constant mode.
    # K is built in batches to keep memory bounded.
    out = []
    norm = np.zeros(vac.modes.shape[1])
    for j in range(0, len(vac.chart.seams), 128):
        d = vac.c[j : j + 128] @ vac.modes
        out.extend(np.sum(d * d, axis=1))
        norm += np.sum(d * d, axis=0)
    return np.array(out), 1 / norm


def exchange(s, K, q):
    a, b = np.asarray(s.full.seams).T
    mask = ~np.isin(a, BALANCE) & ~np.isin(b, BALANCE)
    f = np.exp(-q * q * K[mask] / (4 * KAPPA))
    edges = csr_matrix((-f / 2, (a[mask], b[mask])), shape=(len(s.g),) * 2)
    return edges + edges.T


def cold(pos, x, y, w):
    """Compact C² envelope on both sublattices, equal phase at every owner."""
    radius2 = (pos[:, 0] - x) ** 2 + (pos[:, 1] - y) ** 2
    amp = np.where(radius2 < w * w, (1 - radius2 / (w * w)) ** 3, 0.0)
    amp /= np.linalg.norm(amp)
    use = np.flatnonzero(amp)
    assert np.allclose(amp[use] ** 2 @ pos[use], (x, y))
    return amp


def clock(H, psi):
    """Phase slope against a parked copy after removing the common diagonal."""

    # The hopping operator has norm at most 3/2. Two short Ramsey readings
    # with the cubic term cancelled measure the hopping gain.
    def mean(t):
        c = np.vdot(psi, expm_multiply((-1j * t) * H, psi))
        return c.imag / t

    return (4 * mean(1 / 512) - mean(1 / 256)) / 3


def sample(H, pos, ruler, R, w):
    psi = cold(pos, 0, R, w)
    occupied = np.flatnonzero(psi)
    for j in occupied:
        neighbours = H.indices[H.indptr[j] : H.indptr[j + 1]]
        assert len(neighbours) == 3 and np.allclose(
            np.mean(pos[neighbours], axis=0), pos[j]
        )
        assert np.allclose(
            np.linalg.norm(pos[neighbours] - pos[j], axis=1), 1 / np.sqrt(3)
        )
    # A radial phase imprint has one- and two-unit jumps in y / ELL.
    gain = clock(H, psi)
    rotated = clock(H, psi * np.exp(1j * np.pi / 2 * ruler / ELL))
    B = ELL**2 * (gain - 3 * rotated)
    # Predict the gradient using copies translated to four neighbouring faces.
    bank = np.array(
        [
            [clock(H, cold(pos, x, R + v, w)) for x in (-0.5, 0.5)]
            for v in (-HEIGHT, HEIGHT)
        ]
    )
    slope = (bank[0].mean() - bank[1].mean()) / (2 * HEIGHT)
    # All material endpoints are retained. At the launch the diagonal is
    # constant. Check the distance from the parked stations separately.
    X = ruler - R
    Hpsi = H @ psi
    inward = 2 * Hpsi @ (H @ (X * psi) - X * Hpsi)
    actual = []
    for tau in (0.25, 1.0, 2.0):
        out = expm_multiply((-1j * tau) * H, psi)
        assert abs(np.vdot(out, out) - 1) < 1e-12
        actual.append(float(-(abs(out) ** 2 @ X)))
    return dict(
        count=len(occupied),
        gain=gain,
        side_means=np.mean(bank, axis=1).tolist(),
        radial_mobility=B,
        energy_slope=slope,
        predicted=B * slope,
        inward=inward,
        shifts=actual,
    )
