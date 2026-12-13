"""Two actual records of three ordered triples, including the first disturbance."""

from hashlib import sha256
from pathlib import Path

import numpy as np

from . import steady_floor as f

s = f.s
UNIT = s.UNIT


def apparatus(g):
    w = g.data[0]
    b = w[:, :9].reshape(-1, 3, 3)
    ok = ((b == 1).sum(2) == 2).all(1)
    tags = np.array(
        [
            np.flatnonzero(ok & (w[:, 9] == k) & (b[:, j] == k).any(1))
            for k in (4, 5)
            for j in range(3)
        ]
    )
    assert tags.shape == (6, 27) and np.unique(tags).size == ok.sum() == 162
    e = np.eye(5)
    for k in (0, 2, 4):
        e = e @ ((np.eye(5) + g.signs[k]) / 2)
    a = np.linalg.eigh(e)[1][:, -1]
    assert np.linalg.norm(e - np.outer(a, a)) < 1e-12
    return tags, a


def gram(v):
    x = v.reshape(-1, 4)
    return x.conj().T @ x


def range_score(x):
    return np.rint(UNIT * np.linalg.eigvalsh(x)[[0, -1]]).astype(int).tolist()


def first(v, tags, a):
    # Keep 13 mutually orthogonal labels: T_j, B_j minus T_j, no B.
    x = v.reshape(-1, 5, 4)
    arms = np.zeros((13, *x.shape), complex)
    arms[-1] = x
    for j, rows in enumerate(tags):
        arms[j, rows] = np.outer(a, a) @ x[rows]
        arms[6 + j, rows] = x[rows] - arms[j, rows]
        arms[-1, rows] = 0
    assert np.linalg.norm(arms.sum(0) - x) < 1e-12
    return arms.transpose(1, 2, 0, 3).reshape(-1, 52)


def contractions(arms, tags, a):
    assert np.linalg.norm(gram(arms) - np.eye(4)) < 1e-9
    b = arms.reshape(-1, 5, 13, 4)[tags]
    t = np.einsum("i,qripj->qrpj", a, b)
    same_b = sum(gram(b[j, :, :, j]) for j in range(6))
    same = sum(gram(t[j, :, j]) for j in range(6))
    both = gram(t[:, :, :6])
    disturbed = [gram(t[j]) for j in range(6)]
    untouched = [gram(t[j].sum(axis=1)) for j in range(6)]
    return dict(
        same=range_score(same),
        both=range_score(both),
        same_layout=range_score(same_b),
        surplus=range_score(2 * same - both),
        split_excess=range_score(same - 0.5 * same_b),
        disturbed=[range_score(x) for x in disturbed],
        unrecorded=[range_score(x) for x in untouched],
        change=range_score(sum(disturbed) - sum(untouched)),
    )


def repeat(gates, tags, a):
    # Entire post-record range, including states outside the original band.
    low = []
    for rows in tags:
        v = np.zeros((1260, 5, 27), complex)
        v[rows, :, np.arange(27)] = a
        v = v.reshape(-1, 27)
        for gate in gates:
            v = gate @ v
        p = np.einsum("i,rij->rj", a, v.reshape(-1, 5, 27)[rows])
        low.append(round(np.linalg.svd(p, compute_uv=False)[-1] ** 2 * UNIT))
    return low


def read(mounted=False):
    g = s.Guide()
    tags, a = apparatus(g)
    gates = [g.layer(b) for b in s.LAYERS]
    trials = []
    for off, v in enumerate(f.four()):
        cycle = gates[off:] + gates[:off]
        y = first(v, tags, a)
        t = gram(y[:, :24])
        frames = []
        for _ in range(2):
            for gate in cycle:
                y = gate @ y
            frames.append(contractions(y, tags, a))
        trials.append(
            dict(
                offset=off,
                initial=range_score(t),
                repeat=repeat(cycle, tags, a),
                stops=frames,
            )
        )
    return dict(
        **s.wiring(mounted),
        unit=UNIT,
        floor_sha256=sha256(
            Path(f.__file__).with_suffix(".json").read_bytes()
        ).hexdigest(),
        trials=trials,
    )


verify = s.replay("trials")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
