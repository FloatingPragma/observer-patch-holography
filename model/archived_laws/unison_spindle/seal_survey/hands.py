"""Use only delivered opening settings, trigger words and the local seal lag."""

import numpy as np
from scipy.special import erfi

from ...chime import ports
from ...unison_loom import balance, reader
from ...unison_weave.law import TEST
from .. import law


def step(spindle):
    if spindle:
        return law.STEP
    return np.diag([1.0, 1.0, 1.0, np.exp(-1j * law.THETA), np.exp(-1j * law.THETA)])


def pulse(port, angle):
    c = np.expm1(1j * angle)[..., None, None]
    return np.eye(5) + c * ports.P[port] + c.conj() * ports.Q[port]


def entrance(info, mesh, tape, hands, spindle):
    """Read each local route since its last reset, up to the last three turns."""
    diff = (tape["lo"] - tape["hi"]) / np.sqrt(12)
    edges, side = balance.endpoints(info)
    indices = mesh.port[edges]
    trigger = hands != 0
    start = (np.arange(1, len(diff))[:, None] * trigger[:-1]).max(axis=0, initial=0)
    tick = step(spindle)
    state = np.tile(reader.RESET, (mesh.n, 1))
    for t, z in enumerate(diff[:-1]):
        ids = np.flatnonzero(start <= t)
        state[ids] = state[ids] @ tick.T
        for j in range(3):
            angle = side[ids, j] * z[edges[ids, j]]
            state[ids] = (pulse(indices[ids, j], angle) @ state[ids, :, None])[..., 0]
    state = state @ tick.T
    np.testing.assert_allclose(np.linalg.norm(state, axis=1), 1, atol=2e-11, rtol=0)
    return state, indices, side * diff[-1, edges], start, edges


def detector(homes, lags, spindle):
    powers = {int(t): np.linalg.matrix_power(step(spindle), int(t)) for t in set(lags)}
    return np.stack(
        [TEST[i % 2].conj() @ powers[int(t)] for i, t in zip(homes, lags, strict=True)]
    )


def probability(v, port, x, bra):
    for j in range(3):
        v = (pulse(port[..., j], x[..., j]) @ v[..., None])[..., 0]
    return abs(np.sum(bra * v, axis=-1)) ** 2


def weights():
    """Degree-two trigonometric quadrature for the positive half of a Gaussian."""
    x = 2 * np.pi * np.arange(5) / 5
    k = np.arange(-2, 3)
    chars = np.exp(-(k**2) / 2) * (1 + 1j * erfi(k / np.sqrt(2)))
    w = chars @ np.exp(-1j * k[:, None] * x) / 5
    np.testing.assert_allclose(w.imag, 0, atol=1e-15)
    return x, w.real


def erase(v, port, x, bra):
    grid, w = weights()
    s = np.sign(x)
    cols = []
    for j in range(3):
        varied = np.broadcast_to(x, (5, *x.shape)).copy()
        varied[:, :, j] = s[:, j] * grid[:, None]
        cols.append(w @ probability(v, port, varied, bra))
    # Integrate over all three magnitudes by propagating the second moment.
    moment = v[:, :, None] * v[:, None, :].conj()
    for j in range(3):
        turn = pulse(port[:, j], s[:, j] * grid[:, None])
        rotated = turn @ moment @ turn.conj().swapaxes(-1, -2)
        moment = np.einsum("i,ijkl->jkl", w, rotated)
    cols.append(np.einsum("ni,nij,nj->n", bra, moment, bra.conj()).real)
    return np.stack(cols)


def smooth(p):
    """Small symmetric detector contamination in all sign predictions."""
    if not (np.isfinite(p).all() and np.min(p) > -1e-10 and np.max(p) < 1 + 1e-10):
        raise ArithmeticError("invalid probabilities")
    return 1e-8 + (1 - 2e-8) * np.clip(p, 0, 1)


def ll(p, bits):
    return np.log(np.where(bits, p, 1 - p))


def score(ids, lag, fire, observed, inputs, spindle):
    v, port, x = (z[ids] for z in inputs[:3])
    bra = detector(ids, lag[ids], spindle)
    reset = abs(bra @ reader.RESET) ** 2
    carried = probability(v, port, x, bra)
    lost = erase(v, port, x, bra)
    halt = TEST[ids % 2].conj()
    stopped = np.where(
        fire, abs(halt @ reader.RESET) ** 2, probability(v, port, x, halt)
    )
    actual = smooth(np.where(fire, reset, carried))
    alternative = smooth(
        np.vstack([np.where(fire, reset, lost), reset, carried, stopped])
    )
    bit = observed[ids] > 0
    scores = ll(actual, bit) - ll(alternative, bit)
    names = ("omit_1", "omit_2", "omit_3", "omit_all", "reset", "carry", "stopped")
    return (
        dict(
            n=len(ids),
            reset_count=int(fire.sum()),
            plus=int(bit.sum()),
            **dict(zip(names, scores.sum(1).tolist(), strict=True)),
        ),
        actual,
        reset,
        carried,
    )
