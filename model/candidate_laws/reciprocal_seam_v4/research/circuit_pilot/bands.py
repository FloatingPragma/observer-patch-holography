"""Translation on an enrolled ring. Keep the flux before the first rank fixed."""

from itertools import combinations
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import LinearOperator, cg, eigsh

from ..free_records.release import graph
from ..free_records.box import DEN, G, minimum, cli, prefix


def first(net, n):
    def walk(nodes):
        if len(nodes) == n:
            if net.has_edge(nodes[0], nodes[-1]):
                yield nodes
            return
        for neighbor in sorted(net[nodes[-1]]):
            if neighbor > nodes[0] and neighbor not in nodes:
                yield from walk(nodes + [neighbor])

    for a in sorted(net):
        found = next(walk([a]), None)
        if found:
            return found
    raise ValueError("No enrolled ring")


def sector(n, w):
    # Site of rank zero is x. Other ranks have offsets measured from x.
    k = len(w)
    pos = np.asarray([(0, *t) for t in combinations(range(1, n), k - 1)])
    space = np.diff(pos, axis=1, append=n) - 1
    rows = {tuple(m): i for i, m in enumerate(space)}
    f = prefix(w)
    assert f[-1] == 0
    flux = np.array([np.repeat(f[1:], m + 1) for m in space], float)
    a, b, d = [], [], []
    for i, m in enumerate(space):
        for j in np.flatnonzero(m):
            for step in (1, -1):
                # Move a vacancy from gap j to j-step.
                y = m.copy()
                y[j] -= 1
                y[(j - step) % k] += 1
                a.append(i)
                b.append(rows[tuple(y)])
                d.append(step if (j if step == 1 else (j + 1) % k) == 0 else 0)
    diagonal = G * np.bincount(a, minlength=len(pos)) + np.sum(flux**2, axis=1) / DEN

    def matrix(q):
        vals = (
            -G * np.exp((2j * np.pi * q / n) * np.array(d))
            if q
            else np.full(len(a), -G)
        )
        h = coo_matrix((vals, (a, b)), shape=(len(pos),) * 2).tocsr() + diags(diagonal)
        assert (h - h.conj().T).nnz == 0
        return h

    return matrix, flux, pos


def scan(owners, lower):
    n = len(owners)
    w = tuple(5 if i == lower else 1 for i in range(4))
    mat, flux, pos = sector(n, w)
    e, z = minimum(mat(0))
    dist = abs(pos - pos[:, lower, None])
    radius = np.sqrt((z**2) @ np.sum(np.minimum(n - dist, dist) ** 2, axis=1) / 3)
    modes = np.fft.ifft(flux, axis=1) * np.sqrt(n)
    chi = np.zeros(n)
    first_band = np.zeros(n)
    gaps = []
    for q in range(n // 2 + 1):
        h = mat(q)
        y = z * modes[:, q]
        if not q:
            y = y.real
            y -= z * (z @ y)
        op = LinearOperator(
            h.shape,
            dtype=h.dtype,
            matvec=lambda u: h @ u - e * u + (z * (z @ u) if not q else 0),
        )
        solved, flag = cg(op, y, rtol=1e-11, atol=1e-13)
        assert flag == 0 and np.linalg.norm(op @ solved - y) < 1e-9
        chi[q] = chi[-q] = 4 * np.vdot(y, solved).real / DEN
        if q:
            # Always include every vector in a degenerate lowest line.
            values, vecs = eigsh(
                h,
                k=4,
                which="SA",
                tol=1e-12,
                v0=np.random.default_rng(440 + q).normal(size=len(z)),
            )
            keep = values < values.min() + 1e-9
            assert not keep.all() and min(values) > e + 1e-8
            gap = float(values.min() - e)
            gaps.append(gap)
            power = abs(vecs[:, keep].conj().T @ y) ** 2
            first_band[q] = first_band[-q] = (
                4 * np.sum(power / (values[keep] - e)) / DEN
            )
    assert np.min(chi - first_band) > -1e-8

    def curve(spectrum):
        return [
            float(1 - abs(np.fft.fft(np.arange(n) < m)) ** 2 @ spectrum / (n * m))
            for m in range(1, n + 1)
        ]

    return dict(
        owners=owners,
        lower=lower + 1,
        price=e,
        rms=float(radius),
        gaps=gaps,
        susceptibility=chi.tolist(),
        lowest=first_band.tolist(),
        response=curve(chi),
        residual=curve(chi - first_band),
    )


def run(mounted=False):
    header, net = graph(mounted)
    records = [scan(first(net, n), k) for n in (12, 16, 20, 24) for k in (0, 1)]

    def compact(x):
        if isinstance(x, dict):
            return {i: compact(v) for i, v in x.items()}
        if isinstance(x, list):
            return [compact(v) for v in x]
        return round(x, 7) if isinstance(x, float) else x

    return compact(dict(source=header, orders=records))


if __name__ == "__main__":
    cli(run, __file__)
