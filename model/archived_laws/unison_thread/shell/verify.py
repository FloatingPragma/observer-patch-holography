"""Independent contraction with seam gains and explicit oriented crossings."""

import numpy as np
from ...chime import ports, sphere
from ...unison_loom import connection
from ...unison_spindle.law import STEP
from ...unison_weave.law import PLUS, TEST, setup
from ...unison_shuttle.cycles.paths import arrangements
from ..law import trigger
from ..passage.phase_check import _contacts


def edge_sum(info, tape, rows, frame):
    vectors, eigenvalues, pair, _, starts, _, _, _ = frame
    mesh, _, _, u, _, x = arrangements(info, tape["lab"])
    np.testing.assert_array_equal(mesh.pair, pair)
    a, b = pair.T
    gradients = (vectors[a] - vectors[b]) / np.sqrt(eigenvalues)
    longitudinal = (x - u) @ gradients
    weights = np.tril(np.subtract.outer(np.arange(len(u)), np.arange(len(u))))
    angles = (weights @ longitudinal) * (5 / 18)
    totals = []
    for r in rows:
        total = np.zeros_like(eigenvalues)
        for t, e, i, j, _, _, word, _ in r["events"]:
            left, right, after = (word // m % 3 for m in (27, 9, 3))
            if (left + right) % 2 and left != after:
                total += (1 if i < j else -1) * angles[t - 1] * gradients[e]
        totals.append(np.add.reduceat(total, starts))
    return np.stack(totals)


def direct(info, tape, rows, frame, gain, radii):
    """Full conditional link and hand matrices. No summed phase or hand answers."""
    v, lam, pairs, groups, _, _, nu, _ = frame
    factors = []
    for s in radii:
        # Shell amplitude relative to total side flux, divided by dipole response.
        radial = (nu + 1) * s**nu / (2 * s) if s else (nu == 1).astype(float)
        factors.append(gain * radial[groups] - 1)
    return propagate(info, tape, rows, frame, factors)


def propagate(info, tape, rows, frame, factors):
    """Apply the given mode increments to the kicks at every recorded crossing."""
    v, lam, pairs = frame[:3]
    a, b = pairs.T
    gradient = (v[a] - v[b]) / np.sqrt(lam)
    mesh = connection.Mesh(info)
    np.testing.assert_array_equal(pairs, mesh.ends)
    axes = setup(info)[-1]
    n = len(info["faces"])
    codes = sphere._codes(info).reshape(n, -1, 3).astype(int)
    theta = (tape["lo"] - tape["hi"]) * np.sqrt(connection.S) / 2
    hands = np.tile(PLUS[None, None, :, None], (len(factors), n, 1, 1))
    out = np.full((len(rows), len(factors)), np.nan)
    end = max(r["t"] for r in rows)
    for t in range(end):
        c = np.expm1(1j * theta[t, :, None, None])
        pulse = np.eye(5) + c * ports.P[axes] + c.conj() * ports.Q[axes]
        if t == 0:
            links = np.repeat(pulse[None], len(factors), axis=0)
            electric = np.zeros_like(links)
        hands = STEP @ hands
        current, _ = _contacts(
            mesh.ends, tape["lab"][t], codes[:, t], pulse, links, hands
        )
        ask = trigger(codes[:, t])
        for k, r in enumerate(rows):
            if r["t"] == t + 1:
                j = r["j"]
                if not ask[j]:
                    raise ValueError("unread hand")
                out[k] = abs(TEST[j % 2].conj() @ hands[:, j, :, 0].T) ** 2
        hands[:, ask, :, 0] = PLUS
        if t + 1 < end:
            delta = (np.array(factors) * (current @ gradient)) @ gradient.T
            for i, kick in enumerate(current + delta):
                links[i], electric[i] = mesh.step(links[i], electric[i], kick)
    if not np.all((out >= 0) & (out <= 1)):
        raise ValueError("incomplete conditional forecast")
    return out
