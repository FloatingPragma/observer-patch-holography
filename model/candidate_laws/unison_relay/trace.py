"""Conditional detector predictions from one receiver's delivered L0 records."""

from math import pi, sqrt

import numpy as np

from ..chime import ports, sphere
from ..unison_loom import reader as field
from ..unison_reply.front import _contacts


def _clock():
    """The supplied turn, using the axial and transverse triplet projectors."""
    axis = np.outer(ports.N[1], ports.N[1])
    angle = -1j * pi / 6
    step = np.zeros((5, 5), complex)
    step[:3, :3] = axis + np.exp(angle) * (np.eye(3) - axis)
    step[3:, 3:] = np.exp(angle * (3 + sqrt(5)) / 2) * np.eye(2)
    return step


def probabilities(arm, j=0, *, relay=True, origin=1):
    """Probability of plus at each active read, with zero at all other slots.

    Supply the phase at the specified home in quarter turns and the transport hypothesis.
    The contact words determine the read mask. No sign values, seeds, closing
    meters or detector uniforms enter. Switching the hypothesis holds the
    recorded order and gains fixed, so it is a conditional comparison only.
    """
    info, tape, hand = arm
    if info["level"] != 0 or not np.isfinite(j):
        raise ValueError("expected an L0 delivery and a finite preparation phase")
    mesh = field.layout(info)
    n, t = mesh.n, info["passes"]
    code = sphere._codes(info).reshape(n, t, 3).transpose(1, 0, 2).astype(int)
    slots = np.asarray(tape["lab"])
    angles = (tape["lo"] - tape["hi"]) / sqrt(12)
    if (
        hand.shape != (t, n)
        or slots.shape != code.shape
        or angles.shape != (t, len(mesh.pair))
        or not np.isfinite(angles).all()
        or not np.array_equal(
            np.sort(slots, axis=-1),
            np.broadcast_to(np.sort(info["partners"], axis=-1), slots.shape),
        )
    ):
        raise ValueError("incomplete or inconsistent delivery")
    edges = {tuple(pair): e for e, pair in enumerate(mesh.pair)}
    generators = ports.H[mesh.port]
    step = _clock()
    rays = np.tile(field.RESET, (n, 1))
    rays[origin, 3:] *= np.exp(1j * j * pi / 2)
    result = np.zeros((t, n))
    for k, lab in enumerate(slots):
        turn = field.pulses(generators, angles[k])
        if k == 0:
            links = turn.copy()
            electric = np.zeros_like(links)
        rays = rays @ step.T
        gain = np.zeros(len(edges))
        cursor = np.zeros(n, dtype=int)
        # Each pair is ready when both homes point at the same comparison.
        for a, b in _contacts(lab):
            e = edges[a, b]
            left, right = code[k, a, cursor[a]], code[k, b, cursor[b]]
            cursor[[a, b]] += 1
            x, y, u, v = (left // p % 3 for p in (27, 9, 3, 1))
            if left > 80 or right != 27 * y + 9 * x + 3 * v + u or x + y != u + v:
                raise ValueError("nonreciprocal contact")
            gain[e] = u - x
            lo = turn[e] @ rays[a]
            hi = turn[e].conj().T @ rays[b]
            if u != x and (relay or (x + y) % 2):
                lo, hi = links[e].conj().T @ hi, links[e] @ lo
            rays[a], rays[b] = lo, hi

        after = code[k] // 3 % 3
        read = (after != code[k] // 27).any(axis=1) & (after[:, -1] == 1)
        homes = np.flatnonzero(read)
        amplitude = rays[homes, 0] + np.where(homes % 2, -1j, 1) * rays[homes, 3]
        p = abs(amplitude) ** 2 / 2
        if not np.isfinite(p).all() or np.any(p > 1 + 1e-9):
            raise ArithmeticError("detector normalization lost")
        result[k, homes] = np.minimum(p, 1)
        rays[homes] = field.RESET

        # Only earlier writes drive the transport used at a given read.
        if k + 1 < t:
            _, gradient = field.loops_and_gradient(mesh, links)
            electric += gain[:, None, None] * field.Y - field.H * gradient
            links = links @ field.drift(electric)
    return result
