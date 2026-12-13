"""Compare all two-body probabilities against sparse generators."""

from itertools import combinations
import json
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply


def test_phase_collision():
    data = json.loads(Path(__file__).with_name("headon.json").read_text())
    n = len(data["sites"])
    pairs = list(combinations(range(n), 2))
    x, y = np.transpose(pairs)
    index = {p: i for i, p in enumerate(pairs)}
    layers = []
    for e in np.argsort(data["priority"], kind="stable"):
        t = max(
            (j + 1 for j, m in enumerate(layers) if any(abs(e - f) == 1 for f in m)),
            default=0,
        )
        if t == len(layers):
            layers.append([])
        layers[t].append(e)
    assert layers == data["layers"]

    def generator(layer, free):
        i, j, values = [], [], []
        for a, p in enumerate(pairs):
            for e in layer:
                other = set(p) ^ {e, e + 1}
                if len(other) == 2:
                    i.extend([a, a])
                    j.extend([a, index[tuple(sorted(other))]])
                    values.extend([1, -1])
                if not other and free:
                    i.append(a)
                    j.append(a)
                    values.append(2)
        return coo_matrix(
            (-0.25j * np.pi * np.array(values), (i, j)), shape=(len(pairs),) * 2
        ).tocsr()

    def pulse(t):
        return np.where(abs(t) < 4, np.cos(np.pi * t / 8) / 2, 0)

    q = np.array([1 / 4, -1 / 4, 1 / 6, -1 / 6]) * np.pi
    start = (pulse(x - 15) * pulse(y - 28))[:, None] * np.exp(
        1j * np.outer(x - y + 13, q)
    )
    v = [start, start]
    ops = [[generator(m, f) for m in layers] for f in range(2)]
    for sweep in range(13):
        if sweep:
            for f in range(2):
                for op in ops[f]:
                    v[f] = expm_multiply(op, v[f])
        p = abs(np.asarray(v)) ** 2
        for k, run in enumerate(data["runs"]):
            r = run["records"][sweep]
            assert r["count"] == sweep * len(layers)
            assert abs(abs(p[0, :, k] - p[1, :, k]).sum() / 2 - r["tv"]) < 2e-11
            for f, key in enumerate(["registered", "free"]):
                t = p[f, :, k]
                gap = t @ (y - x)
                expected = [
                    t @ x,
                    t @ y,
                    gap,
                    np.sqrt(t @ ((y - x - gap) ** 2)),
                    t @ (y - x == 1),
                    t @ ((x == 0) | (y == n - 1)),
                ]
                np.testing.assert_allclose(
                    list(r[key].values()), expected, atol=2e-11, rtol=0
                )
