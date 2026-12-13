"""Compare the compact return against every independent one-upper product."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import schur
from scipy.sparse import eye, kron, kronsum

from . import pair_work as p

w = p.w
TARGET = (-7 - 24j) / 25
DELTA = 0.03
TRIANGLES = (
    [(70, 71), (56, 84), (57, 83)],
    [(69, 70), (56, 84), (71, 72)],
)


def single(n):
    one = eye(n, format="csr")
    k = np.arange(n)
    turns = []
    for j in (0, 1):
        idx = k + np.where(k % 2 == j, 1, -1)
        perm = one[np.where((idx < 0) | (idx >= n), k, idx)]
        turns.append((one + 1j * perm) / (1 + 1j))
    return tuple(turns)


def defect(n):
    """Compression by ordered coordinates. All coefficients are small dyadics."""
    a, b = single(n)
    s = b @ a
    q = 2 * eye(n) - (1 - 1j) * s - (1 + 1j) * s.conj().T
    x, y = w.path.coordinates(2, n)
    keep = x * n + y
    a2, b2 = [w.kick.layer(n, i) for i in (0, 1)]
    du = kron(s, s, format="csr")[keep][:, keep] - b2 @ a2
    dq = (
        kronsum(q, q, format="csr")[keep][:, keep]
        - a2.conj().T @ p.operators(n)[1] @ a2
    )
    return dq + (1 - 0.75j) * du + (1 + 0.75j) * du.conj().T


def verify_defect(n):
    m = (16 * defect(n)).tocoo()
    x, y = w.path.coordinates(2, n)
    assert np.array_equal(m.data, np.rint(m.data)) and abs(m.data).max() < 64
    assert max((y - x)[m.row]) <= 3 and max((y - x)[m.col]) <= 3
    squares = m.data.real.astype(int) ** 2 + m.data.imag.astype(int) ** 2
    ceiling = np.ceil(np.sqrt(squares)).astype(int)
    assert np.all(ceiling**2 >= squares) and np.all(ceiling >= 0)
    sums = np.zeros(len(x), int)
    np.add.at(sums, m.row, ceiling)
    assert sums.max() < 128
    return int(sums.max())


def independent():
    """Direct visit probabilities for stationary single inputs."""
    a, b = single(w.N)
    t, v = schur((b @ a).toarray(), output="complex")
    lines = t.diagonal()
    order = np.argsort(-np.angle(lines) % (2 * np.pi))
    # The exact constant line sometimes rounds to a negative phase.
    order = np.roll(order, -np.argmin(abs(lines[order] - 1)))
    u, v = lines[order], v[:, order]
    assert np.max(abs(b @ (a @ v) - v * u)) < 1e-12
    odd = np.stack(
        [np.sum(abs(x - turn @ x) ** 2, axis=0) / 2 for x, turn in [(v, a), (a @ v, b)]]
    )
    q = 2 * (1 - u.real - u.imag)
    return u, odd, q


def control(t, single_data, triangle):
    # Match the full complex return, without using either price.
    u, odd, q = single_data
    pairs = np.asarray(triangle)
    z = np.prod(u[pairs], axis=1)
    weights = np.linalg.solve([np.ones(3), z.real, z.imag], [1, t.real, t.imag])
    weights = np.rint(10**7 * weights).astype(int)
    weights[-1] += 10**7 - weights.sum()
    assert weights.min() > 0
    prob = weights / 10**7
    ratio = prob @ z
    return dict(
        pairs=pairs.tolist(),
        parts_per_ten_million=weights.tolist(),
        returned=[float(ratio.real), float(ratio.imag)],
        q=float(prob @ q[pairs].sum(1)),
        duration=float(2 * p.G * (prob @ odd.sum(0)[pairs].sum(1))),
    )


def read(mounted=False):
    src = Path(p.__file__).with_suffix(".json").read_bytes()
    wire = w.path.step.wire(mounted)
    assert json.loads(src)["manifest_sha256"] == wire["manifest_sha256"]
    a, b = [w.kick.layer(w.N, j) for j in (0, 1)]
    q = p.operators(w.N)[1]
    v = w.launch()
    y = a @ v
    singles = independent()
    rows = []
    for i, kick in enumerate(w.KICKS):
        t = np.vdot(v[:, i], b @ y[:, i])
        mean = np.vdot(y[:, i], q @ y[:, i]).real
        rows.append(
            dict(
                kick=kick,
                returned=[float(t.real), float(t.imag)],
                matched_minus=float((1 - (t * TARGET.conjugate()).real) / 2),
                sign_minus=float(mean / (2 * p.WEIGHT)),
                score=float(2 * (1 - t.real) - 1.5 * t.imag - mean),
                independent=control(t, singles, TRIANGLES[int(i > 0)]),
            )
        )
    return dict(
        manifest_sha256=wire["manifest_sha256"],
        pair_work_sha256=sha256(src).hexdigest(),
        defect_row_units_16=verify_defect(w.N),
        duration_ceiling=float(p.G * (8 / 3 + 40 * DELTA / 9)),
        trials=rows,
    )


if __name__ == "__main__":
    w.cli(read, __file__)
