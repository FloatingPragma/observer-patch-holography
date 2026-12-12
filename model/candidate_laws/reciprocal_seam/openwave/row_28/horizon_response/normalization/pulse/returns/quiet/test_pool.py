"""Independent check by forward stepping and real detector bras."""

import json
import numpy as np
from . import pool


def test_receipt():
    assert pool.record() == json.loads((pool.r.HERE / "pool.json").read_bytes())


def test_bras():
    r = pool.r
    data = json.loads((r.HERE / "pool.json").read_bytes())
    edges, _, c = r.G.setup()
    g = c.T @ c
    d, V = np.linalg.eigh(g)
    K = (V * np.sqrt(d - d * d / 36)) @ V.T - 1j * g / 6
    for item in data["rows"]:
        n = item["age"]
        active, S, L = r.patch(c, edges, n)
        H = sorted(set(active) - set(S))
        A = K[np.ix_(S, S)]
        G = A + 2 * np.eye(len(S))
        B = np.linalg.solve(G, K[np.ix_(S, H)])
        for owner in set(x[2] for x in L):
            b = B[[i for i, x in enumerate(L) if x[2] == owner]]
            assert np.linalg.svd(b, compute_uv=False).min() > 1e-8
        signal = {}
        for j in (114, 130, 163, 71):
            e = np.zeros(len(c))
            e[j] = 3 if j == 163 else -3
            p = np.zeros(27)
            for _ in range(n):
                p -= c.T @ e / 3
                e += c @ p / 3
            q = np.array([c[j, f] * e[j] for f, j, _ in L])
            signal[j] = np.linalg.solve(G, A @ q + 1j * p[S])
        for example in item["examples"]:
            pick = [S.index(f) for f in example["faces"]]
            nuisance = np.column_stack([B] + [signal[j] for j in example["cancel"]])[
                pick, :
            ]
            mode = np.linalg.svd(nuisance.T, full_matrices=True)[2][-1].conj()
            assert np.linalg.norm(mode @ nuisance) < 1e-14
            np.testing.assert_allclose(
                abs(mode @ signal[71][pick]) ** 2 * 4 / 18,
                example["ratio"],
                rtol=1e-7,
                atol=0,
            )
            assert (
                np.linalg.norm(mode.real[:, None] * nuisance) > 1e-12
                or np.linalg.norm(mode.imag[:, None] * nuisance) > 1e-12
            )
