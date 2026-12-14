"""Direct local readout and interval checks of both responses."""

import json

import numpy as np
from mpmath import iv

from . import local_entropy as m

DATA = json.loads(m.OUT.read_bytes())
U = DATA["unit"]


def test_replay_and_active_link():
    assert DATA == m.read()
    for row, guide, ref in zip(
        DATA["cases"],
        json.loads(m.relay.OUT.read_bytes())["cases"],
        json.loads(m.o.OUT.read_bytes())["cases"],
        strict=True,
    ):
        assert row["matched"] < 0.17 * U
        assert len(row["varying"]) == (10 if row["stop"] == 6 else 9)
        # Independent reduction. Copy only the cut, keep both labels and their
        # internal electric write, and trace the other four labels and links.
        s, give, _, f, u = m.relay.prepare(guide["ranks"])
        stop = row["stop"]
        (k,) = s.layers[stop % 4]
        i, j = s.edges[k]
        link = m.transfer.EDGES.index((i, j))
        bit = f[:, link] > 0 if stop == 6 else f[:, link] < 0
        x = np.eye(len(f))[:, give] @ m.o.LINES
        for n in range(stop):
            x = u[n % 4] @ x
        full = np.column_stack([s.words, f])
        inside = [i, j, link + 6]
        cuts = [m.transfer.EDGES.index(tuple(e)) + 6 for e in row["boundary_edges"]]

        def index(v):
            return np.unique(v, axis=0, return_inverse=True)[1].reshape(-1)

        loc = index(full[:, inside + cuts])
        env = index(np.delete(full, inside, axis=1))
        assert len(set(zip(loc, env, strict=True))) == len(f)
        matrices = []
        for v in x.T:
            z = np.zeros((loc.max() + 1, env.max() + 1), complex)
            z[loc, env] = v
            a = np.zeros_like(z)
            a[loc[bit], env[bit]] = v[bit]
            b = z - a
            matrices.append((z @ z.conj().T, -a @ b.conj().T - b @ a.conj().T))
        reg = sum(mat + 0.5 * dr for mat, dr in matrices) / 2
        lam, Q = np.linalg.eigh(reg)
        pos = lam > 1e-11
        assert lam[pos].min() > 0.00025
        assert abs(lam[pos].sum() - 1) < 1e-12
        for n, sgn in enumerate((-1, 1)):
            delta = (matrices[0][1] + sgn * matrices[1][1]) / 2
            deriv = np.diag(Q.conj().T @ delta @ Q).real
            slope = -deriv[pos] @ np.log(lam[pos])
            assert abs(slope - row["decoded"]["entropy_slopes"][n] / U) < 2e-8
            for t, c in zip(m.o.SHIFTS, ((-5, -4, -3), (-2, -4, -1))[n], strict=True):
                pur = np.linalg.norm(reg + t * delta) ** 2
                odd = row["constant_odd"] + sum(z[c] for z in row["varying"])
                assert abs(pur - (row["matched"] - 2 * odd) / U) < 1.3e-11
            assert (
                row["decoded"]["work_slopes"][n] == ref["variations"][n]["work_slope"]
            )


def test_signs_at_finite_precision():
    old = iv.dps
    try:
        iv.dps = 32

        def rate(value):
            return iv.mpf([value - 100000, value + 100000]) / U

        for case in DATA["cases"]:
            ds = dt = 0
            for row in case["varying"]:
                w, a, d, b, c, e = map(rate, row[-6:])
                gap = iv.sqrt(w * w - 4 * d)
                assert w > gap > 0
                factor = 2 * iv.log((w + gap) / (w - gap)) / gap
                ds += factor * (b - a)
                dt += factor * (e - c)
            # .0001 absolute error at each of the two one-copy odd rates.
            h, k = [
                iv.mpf([x - 629000000, x + 629000000]) / U
                for x in case["decoded"]["work_slopes"]
            ]
            determinant = h * dt - k * ds
            alpha = -k / h
            assert ds < 0 < dt and abs(alpha) < 0.32
            if case["stop"] == 6:
                assert determinant < -0.0015 and dt + alpha * ds > 0.015
            else:
                assert determinant > 0.014 and dt + alpha * ds > 0.149
    finally:
        iv.dps = old
