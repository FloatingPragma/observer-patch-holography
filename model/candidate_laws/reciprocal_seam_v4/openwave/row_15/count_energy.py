"""Which whole turns do the four continuing counts of each isolated fragment resolve?"""

from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ..row_13 import fragment_meter as f
from ..row_13.joint_rates import replay
from . import fragment_branch as b

UNIT = 10**8
T = np.arange(4)
PORTS = np.exp(2j * np.pi * np.outer(T, T) / 4)


def visits(left):
    """Local signed swaps, counting the fourth electric wait."""
    w = f.WORDS
    lookup = {tuple(row): n for n, row in enumerate(w)}
    for links in f.LAYERS:
        h = np.diag(f.SQUARES / 108)
        for k in links:
            j = k if left else k - 6
            if 0 <= j < 5:
                trans = w.copy()
                trans[:, [j, j + 1]] = trans[:, [j + 1, j]]
                i = np.array([lookup[tuple(row)] for row in trans])
                h += np.eye(len(w)) * f.G
                h[np.arange(len(w)), i] -= np.where(
                    (w[:, j] == 1) & (w[:, j + 1] == 1), -f.G, f.G
                )
        yield h


def ports(z):
    return np.stack([(1 + z.real) / 2, (1 + z.imag) / 2], axis=-1)


def encode(x):
    return np.rint(np.asarray(x) * UNIT).astype(int).tolist()


def half(left):
    u, duration, occupied, _ = f.half(left)
    z, v = np.linalg.eig(u)
    idx = np.argsort((-np.angle(z)) % (2 * np.pi))
    v = v[:, idx]
    z = z[idx]
    q = (-np.angle(z)) % (2 * np.pi)
    current = v
    history = []
    adjacent = []
    duration_direct = np.zeros(len(v))
    for h in visits(left):
        history.append(current)
        duration_direct += np.sum(current.conj() * (h @ current), axis=0).real
        after = expm(-1j * h) @ current
        adjacent.append(np.sum(current.conj() * after, axis=0))
        current = after
    np.testing.assert_allclose(current, v * z, atol=1e-11, rtol=0)
    np.testing.assert_allclose(
        duration_direct, (v.conj().T @ duration @ v).diagonal(), atol=1e-10, rtol=0
    )
    # Supply one common phase ramp per stationary calibration. The four-port
    # settings do not use the visit costs.
    aligned = np.array(history) * np.exp(1j * T[:, None, None] * q / 4)
    weights = np.sum(abs(np.einsum("kt,tan->kan", PORTS, aligned) / 4) ** 2, axis=1)
    n = weights.argmax(axis=0)
    price = q + 2 * np.pi * n
    corrected = aligned * PORTS[:, n][:, None, :]
    c = np.einsum("tan,san->tsn", corrected.conj(), corrected)
    panel = dict(
        sweep=encode(ports(z)),
        adjacent=encode(ports(np.mean(adjacent, axis=0))),
        history=encode(weights.T),
        duration=encode(duration_direct),
    )
    return panel, c, price, v[occupied]


def both(c, e, offset):
    """Superpose four delays with the same extra Fourier phase on both histories together."""
    ix = (T + offset) % 4
    gram = c[:, :, :, None] * e[ix[:, None], ix[None, :]][:, :, None, :]
    return (
        np.einsum(
            "kij,ijab->kab", PORTS.conj()[:, :, None] * PORTS[:, None, :], gram
        ).real
        / 16
    )


def read(mounted=False):
    m, chart = b.source(mounted)
    chart["branch_sha256"] = sha256(
        Path(b.__file__).with_suffix(".json").read_bytes()
    ).hexdigest()
    left, x, p, v = half(True)
    right, y, q, w = half(False)
    joint = np.array([both(x, y, t) for t in T])
    locked = joint[0]
    best = locked.argmax(0)
    a, b0 = np.unravel_index((locked.max(0) - locked[0]).argmax(), best.shape)
    # Reuse the two successful P_A +/- iP_B probes. No new launch fit.
    a0 = m @ b.PAIR.T
    amp = np.kron(v.conj().T, w.conj().T) @ a0
    energy = (p[:, None] + q).ravel()
    prob = abs(amp) ** 2
    success = prob.sum(0)
    np.testing.assert_allclose(
        success, np.sum(abs(a0) ** 2, axis=0), rtol=0, atol=1e-13
    )
    return dict(
        **chart,
        unit=UNIT,
        left=left,
        right=right,
        paired=dict(
            locked_winners=np.bincount(best.ravel(), minlength=4).tolist(),
            example=[int(a), int(b0)],
            four_origins=encode(joint[:, :, a, b0]),
            independent_gap=int(
                round(UNIT * np.min(joint.mean(0)[0] - joint.mean(0)[1:].max(0)))
            ),
            least=encode([energy.min()]),
            greatest=encode([energy.max()]),
        ),
        pair_success=success.tolist(),
        pair_mean=encode(energy @ prob / success),
        absolute_mass=None,
    )


verify = replay("left", "right", "pair_mean")

if __name__ == "__main__":
    f.e.cli(read, __file__, verify=verify)
