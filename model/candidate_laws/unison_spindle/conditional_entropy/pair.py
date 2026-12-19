"""A random setting in the delivered packet with no effect on later transfers."""

import numpy as np
from scipy.special import erf, erfinv, entr

from ...chime import ports, sphere
from ...unison_loom import reader, connection
from ...unison_weave.law import TEST
from .. import clock, law
from ..causal_clock.records import words

WIDTH = 24
ROOT = np.sqrt(12)


def design(info, tape):
    """Return two collections of settings and the fair index choosing between them."""
    mesh = reader.layout(info)
    n = min(info["passes"], WIDTH)
    raw = sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    ask = (raw // 27 != raw // 3 % 3).any(axis=2).T
    a, b, x, y = words(info, mesh).transpose(2, 0, 1)
    delta = tape["lo"] - tape["hi"]
    np.testing.assert_array_equal(x, (a + b) // 2 + (a + b) % 2 * (delta > 0))
    np.testing.assert_array_equal(a + b, x + y)
    allowed = (mesh.slot == 2).all(axis=1)
    left, right = mesh.pair.T
    mask = allowed & ask[:n, left] & ask[:n, right]
    mask[0] = False
    t, e = np.nonzero(mask)
    homes = mesh.pair[e]
    if np.unique(t[:, None] * mesh.n + homes).size != 2 * len(t):
        raise ValueError("overlapping hands")
    z = delta[t, e] / ROOT
    u = erf(abs(z) / np.sqrt(2))
    if np.any((u <= 0) | (u >= 1) | (u == 0.5)):
        raise ValueError("unresolved magnitude")
    tail = np.minimum(u, 1 - u)
    values = np.stack([tail, 1 - tail])
    arms = np.repeat(delta[None, :n], 2, axis=0)
    arms[:, t, e] = np.sign(z) * np.sqrt(24) * erfinv(values)
    choice = (u > 0.5).astype(int)
    np.testing.assert_allclose(
        arms[choice, t, e], delta[t, e], atol=1.0e-9, rtol=1.0e-9
    )
    np.testing.assert_array_equal(arms[0] > 0, arms[1] > 0)
    return mesh, ask[:n], t, e, homes, arms, choice


def direct(info, mesh, ask, contrasts):
    """Compute both clocks independently of the outcomes by the native matrix rule."""
    m = connection.Mesh(info)
    np.testing.assert_array_equal(mesh.pair, m.ends)
    table = words(info, mesh)[: len(ask)]
    gain = table[:, :, 2] - table[:, :, 0]
    move = (gain != 0) & ((table[:, :, 0] + table[:, :, 1]) % 2 == 1)
    hand = np.tile(reader.RESET, (2, 2, mesh.n, 1))
    result = np.zeros((2, 2, len(ask), mesh.n))
    for t, active in enumerate(ask):
        phase = np.expm1(1j * contrasts[:, t] / ROOT)[:, :, None, None]
        pulse = (
            np.eye(5) + phase * ports.P[mesh.port] + phase.conj() * ports.Q[mesh.port]
        )
        if not t:
            link = pulse[0].copy()
            electric = np.zeros_like(link)
        hand[0] = hand[0] @ law.STEP.T
        hand[1, :, :, 3:] *= np.exp(-1j * clock.LOW)
        for edges in mesh.visits:
            i, j = mesh.pair[edges].T
            turn = pulse[:, edges]
            hand[:, :, i] = (turn @ hand[:, :, i, :, None])[..., 0]
            hand[:, :, j] = (reader.adjoint(turn) @ hand[:, :, j, :, None])[..., 0]
            k = edges[move[t, edges]]
            if len(k):
                a, b = mesh.pair[k].T
                hand[:, :, a], hand[:, :, b] = (
                    (reader.adjoint(link[k]) @ hand[:, :, b, :, None])[..., 0],
                    (link[k] @ hand[:, :, a, :, None])[..., 0],
                )
        ids = np.flatnonzero(active)
        amplitude = (hand[:, :, ids] * TEST[ids % 2].conj()).sum(3)
        result[:, :, t, ids] = abs(amplitude) ** 2
        hand[:, :, ids] = reader.RESET
        if not np.array_equal(hand[:, 0], hand[:, 1]):
            raise ValueError("a changed setting has escaped the two resets")
        if t + 1 < len(ask):
            link, electric = m.step(link, electric, gain[t])
    return result


def polynomial(info, ask, arms):
    forecasts = np.zeros((2, 2, *ask.shape))
    for j, delta in enumerate(arms):
        rows = clock.design(dict(info, passes=len(ask)), delta, ask.astype(int))
        for i, params in enumerate(
            ((clock.LOW, clock.RHO * clock.LOW), (0.0, clock.LOW))
        ):
            forecasts[i, j, rows["write"] - 1, rows["receiver"]] = clock.chance(
                rows, *params
            )
    return forecasts


def predict(info, tape):
    mesh, ask, t, e, homes, arms, choice = design(info, tape)
    p = direct(info, mesh, ask, arms)
    alternate = polynomial(info, ask, arms)
    error = np.max(abs(p - alternate))
    if error > 1.0e-7 or not np.isfinite(p).all() or p.max() > 1 + 1.0e-8:
        raise ValueError("independent probability mismatch")
    rest = ask.copy()
    rest[t[:, None], homes] = False
    np.testing.assert_array_equal(p[:, 0, rest], p[:, 1, rest])
    pair = p[:, :, t[:, None], homes].clip(0.0, 1.0)
    return dict(ask=ask, t=t, e=e, homes=homes, choice=choice, prob=pair, error=error)


def score(pred, signs, arm):
    ask = pred["ask"]
    np.testing.assert_array_equal(signs[: len(ask)] != 0, ask)
    t, homes, choice = pred["t"], pred["homes"], pred["choice"]
    plus = signs[t[:, None], homes] > 0
    # Each pair gives one randomization. Use both probabilities in the same density.
    p = pred["prob"]
    a = np.where(plus, p, 1 - p).prod(3)
    if np.any(a <= 0):
        raise ArithmeticError("check zero likelihood independently")
    j = np.arange(len(t))
    chosen = a[arm, choice, j]
    rival = a[1 - arm, choice, j]
    lr = 2 * a[arm] / a[arm].sum(0)
    blank = np.arange(0, len(t) - 1, 2)
    entropy = (entr(p[arm]) + entr(1 - p[arm])).sum(2)
    return dict(
        encounters=len(t),
        upper=int(choice.sum()),
        signs=int(plus.size),
        log_e=float(np.log(lr[choice, j]).sum()),
        reversed=float(np.log(lr[1 - choice, j]).sum()),
        blank=float(np.log(lr[choice[blank + 1], blank]).sum()),
        clock=float(np.log(chosen / rival).sum()),
        entropy_sum=float(np.abs(entropy[1] - entropy[0]).sum()),
        peak=float(np.max(abs(entropy[1] - entropy[0]), initial=0)),
        check=float(pred["error"]),
    )
