"""Stationarity certificates using only measured incoming transports."""

from itertools import combinations
import numpy as np
from scipy.spatial import cKDTree
from .wave import E, Z, require


def certificates(z, mixing):
    # z[t] moves the t-th state to the next one.
    require(z.ndim == 3 and np.max(abs(abs(z) - 1)) <= Z, "unit links")
    z = z.reshape(len(z), -1)
    out = {}
    if len(z) >= 3:
        # Diagonal entries of (U_b-U_a)^* (U_c-U_a), divided by n^2.
        # Measure in infinity norm, retaining overlaps.
        sig = (z[1:-1] - z[:-2]) * (z[2:] - z[:-2]).conj()
        tol = 2 * (8 * Z + 4 * Z**2) + 1.0e-10

        def ties(frame):
            order = np.argsort(frame.real)
            left = 0
            pairs = set()
            for end, j in enumerate(order):
                while frame[j].real - frame[order[left]].real > tol:
                    left += 1
                for i in order[left:end]:
                    if abs(frame[i].imag - frame[j].imag) <= tol:
                        pairs.add(tuple(sorted((i, j))))
            return pairs

        local = [ties(sig[i]) for i in range(len(sig))]
        # Recheck the intersection as one box in the full product space.
        bad = set.intersection(*local)
        full = np.column_stack([sig.T.real, sig.T.imag])
        require(bad == cKDTree(full).query_pairs(tol, p=np.inf), "joint separation")
        out.update(triples=len(local), single=sum(not t for t in local), tied=len(bad))
    if mixing and len(z) >= 6:
        v = z[1:] * z[:-1].conj()
        tol = 2 * (2 * Z + Z**2) + 1.0e-10
        shape = (len(v) - 4, v.shape[1])
        low = np.full(shape, np.inf)
        for i, j in combinations(range(5), 2):
            a = slice(i, i + shape[0])
            b = slice(j, j + shape[0])
            direct = abs(v[a] - v[b])
            cross = abs(z[1:][a] * z[:-1][b] - z[1:][b] * z[:-1][a])
            require(np.max(abs(direct - cross)) < 2 * tol, "two ratio checks")
            low = np.minimum(low, np.minimum(direct, cross) - tol)
        out.update(
            sixes=len(low),
            separated=int((low.min(axis=1) > 0).sum()),
            uncertain=int((low.max(axis=0) <= 0).sum()),
            weakest=float(low.max(axis=0).min()),
        )
    return out


def identify(initial, links, near, rev, dist, exits, n, b):
    # First recorded CR only. No L, later A, calibration arm or launch sign.
    # The edge transport for that contact is given before the pulse crosses.
    C = 2 * np.ones((3, 3)) / 3 - np.eye(3)
    split = len(links) // 2
    result = {}
    for s, k in ((1, "plus"), (-1, "minus")):
        a = initial.copy()
        delta = Z * np.sqrt(a.size)
        rejected = []
        for z, y in zip(links, exits, strict=True):
            delta += n * Z * np.linalg.norm(a) + 1.0e-10
            x = n * z * a[near, rev] - 1.0j * s * b * a
            # Total of the two exit powers is invariant under choosing a channel basis.
            tolerance = 2 * delta * (2 * abs(x) + delta) + 2 * E
            rejected.append(abs(2 * abs(x) ** 2 - y) > tolerance)
            a = x @ C
        fail = np.stack(rejected)
        held = fail[split:, dist[0] >= 2]
        result[k] = dict(
            origin=int(fail[:split, 0].sum()),
            remote=int(held.sum()),
            sites=int(held.any(axis=(0, 2)).sum()),
            all=int(fail.sum()),
        )
    result.update(
        origin=split * 3, sites=int(np.sum(dist[0] >= 2)), remote=int(held.size)
    )
    return result
