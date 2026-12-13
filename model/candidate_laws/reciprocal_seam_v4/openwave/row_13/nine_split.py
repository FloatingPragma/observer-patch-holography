"""Stationary cost of two determinant fragments beside the parked companion."""

from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.linalg import expm, schur
from scipy.sparse import csr_matrix

from . import steady_pair as s

UNIT = 10**9


def panel(g, companion, cut):
    """Project the original ten directly, keeping every electric wait."""
    words = g.data[0]
    ix = np.flatnonzero(
        (words[:, -1] == companion) & ((words[:, :cut] == 1).sum(1) == 3)
    )
    n = len(ix)
    cols = csr_matrix(
        (
            np.tile(g.det, n),
            ((5 * ix[:, None] + np.arange(5)).ravel(), np.repeat(np.arange(n), 5)),
        ),
        shape=(len(words) * 5, n),
    )
    u = np.eye(n, dtype=complex)
    d = np.zeros_like(u)
    joined = cols
    for matching in s.LAYERS:
        joined = g.layer(tuple(k for k in matching if k != 8)) @ joined
        active = tuple(j for j in matching if j not in (cut - 1, 8))
        h = (cols.T @ g.generator(active) @ cols).toarray()
        gate = expm(-1j * h)
        delta = g.layer(active) @ cols - cols @ gate
        assert np.linalg.norm(delta) < 1e-11
        d += u.conj().T @ h @ u
        u = gate @ u
    t, v = schur(u, output="complex")
    z = np.diag(t)
    z = z / abs(z)
    gap = np.min(abs(z[:, None] - z) + np.eye(n))
    assert gap > 0.00012
    assert np.linalg.norm(v.conj().T @ v - np.eye(n)) < 1e-11
    assert np.linalg.norm(u @ v - v * z) < 1e-12
    price = np.einsum("ij,ij->j", v.conj(), d @ v).real
    assert min(price) > 0 and np.linalg.norm(d, 2) < 21
    return words[ix], price, v, (cols.T @ joined).toarray(), u


def contrast(a, x, branch):
    # The propagator here is compressed only for the cross term.
    # Both arms use the full outgoing norm including non-determinants.
    ports = []
    for t, y in ((branch, x), (x, branch)):
        r = np.vdot(t, a @ y)
        size = 1 + np.vdot(branch, branch).real
        ports.extend(
            round(UNIT * (size + 2 * (r * z).real) / 4) for z in (1, -1, 1j, -1j)
        )
    return ports


def record(words, price, v, join, split, cut):
    # Report whole-guide cost via a probability with full scale 32.
    mean = (abs(v) ** 2) @ price
    labels = ["".join({1: "C", 4: "U", 5: "L"}[j] for j in w) for w in words]
    nl = (words[:, :cut] == 5).sum(1)
    left = 1 - nl
    f = (v * price) @ v.conj().T
    signal = abs(np.diag(f @ join - join @ f))
    minima = []
    for q in sorted(set(left)):
        mass = (abs(v[left == q]) ** 2).sum(0)
        selected = mass > 0.5
        assert np.linalg.norm(mass - selected.astype(int)) < 1e-10
        index = np.argmax(signal * (left == q))
        assert left[index] == q
        x = np.eye(len(f))[:, index]
        branch = f[:, index] / 16 - x
        minima.append(
            dict(
                control=labels[index],
                joined=contrast(join, x, branch),
                divided=contrast(split, x, branch),
                left_charge=int(q),
                lines=int(selected.sum()),
                least=round(min(price[selected]) * UNIT / 32),
            )
        )
    return dict(
        cut=cut,
        sectors=minima,
        sharp={a: round(x * UNIT / 32) for a, x in zip(labels, mean, strict=True)},
    )


def read(mounted=False):
    g = s.Guide()
    out = {}
    for name, h in (("N", 4), ("P", 5)):
        out[name] = [record(*panel(g, h, c), c) for c in range(3, 7)]
    return dict(
        chart=s.wiring(mounted),
        unit=UNIT,
        source_sha256=sha256(
            Path(s.__file__).with_suffix(".json").read_bytes()
        ).hexdigest(),
        **out,
    )


verify = s.replay("N", "P")

if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
