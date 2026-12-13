"""First vacancy contact and the first failure of the three-sign guarantee."""

from hashlib import sha256
from itertools import combinations
from pathlib import Path

import numpy as np

from . import steady_floor as f

s = f.s
m = s.p.e.m


def rates(effect):
    basis = np.eye(4)
    probes = [*basis]
    for i, j in combinations(range(4), 2):
        probes.extend((basis[i] + z * basis[j]) / np.sqrt(2) for z in (1, 1j))
    x = np.column_stack(probes)
    return np.rint(np.diag(x.conj().T @ effect @ x).real * s.UNIT).astype(int).tolist()


def gram(t):
    u = t.reshape(-1, 4)
    return u.conj().T @ u


def neighbours(words):
    sites = np.where(words == 1)[1].reshape(-1, 6)
    return (sites[:, 1::2] - sites[:, ::2] == 1).all(1)


def read(mounted=False):
    route = m.route(11, mounted)
    ten = s.wiring(mounted)
    assert route["holders"][1:] == ten["holders"]
    assert route["priorities"][1:] == ten["priorities"]
    assert route["layers"] == [[7, 3, 0], [8, 2, 6], [5, 9, 1], [4]]
    data = m.sector(11)[0]
    w, _, _, cuts = data
    g = s.Guide()
    a = g.data[0]
    np.testing.assert_array_equal(w[w[:, 0] == 0, 1:], a)
    v = np.zeros((len(w), 5, 4), complex)
    old = f.four()[0]
    v[w[:, 0] == 0] = old.reshape(-1, 5, 4)
    eye = np.eye(5)
    tr = [(eye + t - 1j * (eye - t)) / 2 for t in g.signs]
    gates = [m.gate(k, data, tr) for k in range(10)]
    phase = np.exp(-1j * (cuts**2).sum(1) / 108)[:, None, None]
    even = eye
    for k in (0, 2, 4):
        even = even @ (eye + g.signs[k]) / 2
    moved = w[:, 0] != 0
    adj, near = neighbours(w), neighbours(a)
    rows = []
    for j in range(1, 7):
        v *= phase
        for k in route["layers"][(j - 1) % 4]:
            gates[k](v)
        old = g.layer(s.LAYERS[(j - 1) % 4]) @ old
        t, z = even @ v, even @ old.reshape(-1, 5, 4)
        np.testing.assert_allclose(gram(v), np.eye(4), atol=1e-10, rtol=0)
        if j <= 5:
            assert np.linalg.norm(gram(t) - gram(z)) < 1e-11
        if j == 1:
            omega = np.hypot(m.RATE, 1 / 216)
            hop = (m.RATE * np.sin(omega) / omega) ** 2
            lost = hop * gram(z[near & (a[:, 0] == 1)])
            assert np.linalg.norm(gram(t[adj]) + lost - gram(z[near])) < 1e-11
        rows.append(
            dict(
                count=j,
                even=rates(gram(t)),
                original=rates(gram(z)),
                adjacent=rates(gram(t[adj])),
                original_adjacent=rates(gram(z[near])),
                spare_filled=rates(gram(v[moved])),
                even_and_filled=rates(gram(t[moved])),
            )
        )
    return dict(
        **route,
        manifest=ten["manifest"],
        floor_sha256=sha256(
            Path(f.__file__).with_suffix(".json").read_bytes()
        ).hexdigest(),
        unit=s.UNIT,
        stops=rows,
    )


verify = s.replay("stops")

if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
