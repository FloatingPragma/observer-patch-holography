"""Price a single gap check when neutral positions start uniformly."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix, kron, vstack

from . import paid_survival as s

OUT = Path(__file__).with_suffix(".json")


def uniform(g):
    words = g.data[0].copy()
    words[words == 0] = 4
    base, order, counts = np.unique(
        words, axis=0, return_inverse=True, return_counts=True
    )
    m = int(counts[0])
    assert (counts == m).all()
    columns = csr_matrix(
        (np.ones(len(words)) / np.sqrt(m), (np.arange(len(words)), order)),
        shape=(len(words), len(base)),
    )
    return base, kron(columns, np.eye(5), format="csr"), m


def split(g):
    words, u, m = uniform(g)
    # Each potential hole must work, including the two ends of the guide.
    vac = words == 4
    ranks = (words == 1).cumsum(axis=1)
    interior = ~(vac[:, 0] | vac[:, -1])
    valid = interior & (((ranks % 3) == 0) | ~vac).all(1)
    need = ((ranks == 3) & vac).any(1)
    rows = []
    for i in np.flatnonzero(valid):
        b = g.det[None, :] if need[i] else np.eye(5)
        rows.append(kron(csr_matrix(([1], ([0], [i])), shape=(1, len(words))), b))
    v = u @ vstack(rows, format="csr").T
    return u, v, m


def matrices(g, v, start):
    y = v
    pairs = []
    for j, layer in enumerate(s.p.layers(start)):
        h = g.generator(layer)
        pairs.append((g.layer(layer), s.WEIGHTS[(j + start) % 4] * (h @ y)))
        y = pairs[-1][0] @ y
    z = 0 * v
    for t, w in reversed(pairs):
        z = t.conj().T @ z + w
    z = z / sum(s.WEIGHTS)
    small = v.T @ z
    cross = z - v @ small
    return small.toarray(), (cross.conj().T @ cross).toarray()


FLOOR = {"N": 1.169, "P": 1.520}
CROSS = 0.78


def certify(h, g2, floor):
    for a in [h - floor * np.eye(len(h)), CROSS**2 * np.eye(len(h)) - g2]:
        a[np.diag_indices_from(a)] -= 0.0002
        r = np.linalg.cholesky(a)
        assert np.linalg.norm(a - r @ r.conj().T, np.inf) < 1e-9


def odd(g, x):
    """Compare neutral labels without resolving which one is the vacancy."""
    words = g.data[0]
    indices = {tuple(w): i for i, w in enumerate(words)}
    sites = np.where((words == 0) | (words == 4))[1].reshape(len(words), -1)
    ix = np.arange(len(words))
    rows = x.reshape(-1, 5)
    rates = []
    for a in range(sites.shape[1]):
        for b in range(a):
            t = words.copy()
            t[ix, sites[:, [a, b]].T] = words[ix, sites[:, [b, a]].T]
            moved = rows[[indices[tuple(w)] for w in t]]
            rates.append(np.linalg.norm(rows - moved) ** 2 / 4)
    return rates


def launch(g, side, flip=False):
    parts = [5, 4, 4, 5] if side == "N" else [5, 4, 4, 4]
    z = np.zeros((len(g.data[0]), 5), complex)
    for j, a in enumerate(parts):
        if a == 4:
            w = parts + [1] * 6
            w[j] = 0
            z[(g.data[0] == w).all(1)] = g.det * (-1 if flip and j == 1 else 1)
    return z.ravel() / np.linalg.norm(z)


def run():
    raw = s.OUT.read_bytes()
    old = json.loads(raw)
    route = s.p.f.cuts.s.wiring(False)
    assert all(old[k] == v for k, v in route.items())
    data = dict(
        **route,
        unit=s.UNIT,
        survival_sha256=sha256(raw).hexdigest(),
        weights=list(s.WEIGHTS),
        coupling=round(CROSS * s.UNIT),
    )
    for side in "NP":
        g, allcols = s.p.f.panel(side)
        u, v, m = split(g)
        gap = allcols[:, :1440]
        assert np.linalg.norm((gap @ (gap.T @ v) - v).data) < 1e-10
        for start in range(4):
            h, q = matrices(g, v, start)
            certify(h, q, FLOOR[side])
        controls = {}
        for name, x in [
            ("equal", launch(g, side)),
            ("reversed", launch(g, side, True)),
        ]:
            control = s.observe(g, gap, 1, x)
            controls[name] = dict(
                gap=control["gap"][0],
                odd=s.p.digits(odd(g, x)),
                visits=control["visits"],
                prices=control["prices"],
            )
        if side == "P":
            x = s.early(g)
            controls["early"] = dict(
                gap=old["early"]["gap"][0], odd=s.p.digits(odd(g, x))
            )
        data[side] = dict(
            neutral=m,
            dimension=u.shape[1],
            certain=v.shape[1],
            floor=round(FLOOR[side] * s.UNIT),
            controls=controls,
        )
    return data


if __name__ == "__main__":
    OUT.write_text(json.dumps(run(), indent=2) + "\n")
