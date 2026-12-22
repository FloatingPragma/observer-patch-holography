"""Conditional pair prediction from a delivered two-write L0 prefix.

Use the two vacancy paths meeting on 6–15. No signs, field meters,
simulator state, seed or detector uniforms enter the prediction.
A Relay tape specifies a control trajectory, never a Knot outcome.
"""

from math import pi, sqrt

import numpy as np

from ..chime import ports
from ..unison_loom import reader as field
from ..unison_reply.front import _contacts, _words

SITES = (12, 3)
ORIGINS = (6, 15)


def _tick():
    """Axial triplet frequency zero, tangent frequency one, scalar doublet."""
    axis = np.outer(ports.N[1], ports.N[1])
    phase = -1j * pi / 6
    clock = np.zeros((5, 5), complex)
    clock[:3, :3] = axis + np.exp(phase) * (np.eye(3) - axis)
    clock[3:, 3:] = np.exp(phase * (3 + sqrt(5)) / 2) * np.eye(2)
    return clock


def directions(arm):
    """Return {12: basis, 3: basis} just before the second read.

    Each 5 by 2 matrix retains the phases of its two transported columns.
    The one joint sign is applied separately in joint(). An extra coupling,
    reset or changed destination invalidates this particular preparation.
    """
    info, tape, _ = arm
    if info["level"] != 0 or info["passes"] < 2:
        raise ValueError("expected two active L0 writes")
    mesh = field.layout(info)
    index = {tuple(ab): e for e, ab in enumerate(mesh.pair)}
    words = _words(info)[:2]
    lab = tape["lab"][:2]
    angles = (tape["lo"][:2] - tape["hi"][:2]) / sqrt(12)
    if (
        words.shape != (2, 20, 3)
        or lab.shape != words.shape
        or angles.shape != (2, 30)
        or not np.isfinite(angles).all()
        or not np.all(np.sort(lab, axis=-1) == np.sort(info["partners"], axis=-1))
    ):
        raise ValueError("incomplete prefix")
    loads = list(info["initial_loads"])
    if any(loads[a] != 0 for a in ORIGINS):
        raise ValueError("expected vacancies at both origins")
    hands = {a: np.eye(5, dtype=complex)[:, [0, 3]] for a in ORIGINS}
    tags = list(range(20))
    meetings = []
    clock = _tick()
    for k, (row, order) in enumerate(zip(words, lab, strict=True)):
        turns = field.pulses(ports.H[mesh.port], angles[k])
        if k == 0:
            links = turns.copy()
        for tag in hands:
            hands[tag] = clock @ hands[tag]
        cursor = [0] * 20
        gains = np.zeros(30)
        for a, b in _contacts(order):
            e = index[a, b]
            w, r = int(row[a, cursor[a]]), int(row[b, cursor[b]])
            cursor[a] += 1
            cursor[b] += 1
            x, y, u, v = (w // p % 3 for p in (27, 9, 3, 1))
            if (
                w > 80
                or r != 27 * y + 9 * x + 3 * v + u
                or x + y != u + v
                or abs(u - v) > 1
                or (x, y) != (loads[a], loads[b])
            ):
                raise ValueError("inconsistent contact words")
            loads[a], loads[b] = u, v
            gains[e] = u - x
            if x == y and x != 1:
                meetings.append((k, a, b, tags[a], tags[b]))
            for site, reverse in ((a, False), (b, True)):
                tag = tags[site]
                if tag in hands:
                    turn = turns[e].conj().T if reverse else turns[e]
                    hands[tag] = turn @ hands[tag]
                    if u != x:
                        link = links[e].conj().T if reverse else links[e]
                        hands[tag] = link @ hands[tag]
            if u != x:
                tags[a], tags[b] = tags[b], tags[a]
        after = row // 3 % 3
        asked = (after != row // 27).any(axis=1) & (after[:, -1] == 1)
        ends = tuple(tags.index(tag) for tag in ORIGINS)
        if any(asked[site] != (k == 1) for site in ends):
            raise ValueError("early or missing read")
        if k == 0:
            _, force = field.loops_and_gradient(mesh, links)
            electric = gains[:, None, None] * field.Y - field.H * force
            links = links @ field.drift(electric)
    if meetings != [(0, 6, 15, 6, 15)] or ends != SITES:
        raise ValueError("different encounter or outputs")
    for basis in hands.values():
        np.testing.assert_allclose(
            basis.conj().T @ basis, np.eye(2), atol=2e-12, rtol=0
        )
        np.testing.assert_allclose(basis[:3, 1], 0, atol=2e-12)
        np.testing.assert_allclose(basis[3:, 0], 0, atol=2e-12)
    return dict(zip(ends, (hands[tag] for tag in ORIGINS), strict=True))


def native(site):
    """Parity-calibrated TEST vector."""
    v = np.zeros(5, complex)
    v[0], v[3] = 1, 1j if site % 2 else 1
    return v / sqrt(2)


def joint(dirs, analyzers=None, *, coupled=True):
    """Joint sign probabilities, rows (+,−) at 12 and columns (+,−) at 3.

    The analyzers map each site to its normalized five-dimensional plus ray.
    Minus includes the entire orthogonal complement. There is no filtering.
    """
    factors = []
    for site in SITES:
        ray = (
            native(site) if analyzers is None else np.asarray(analyzers[site], complex)
        )
        if ray.shape != (5,) or not np.isclose(
            np.vdot(ray, ray), 1, atol=1e-12, rtol=0
        ):
            raise ValueError("expected a unit five-vector")
        plus = np.outer(ray, ray.conj())
        factors.append((plus, np.eye(5) - plus))
    amplitudes = np.ones((2, 2), complex) / 2
    if coupled:
        amplitudes[1, 1] *= -1
    pair = dirs[12] @ amplitudes @ dirs[3].T
    table = np.array(
        [[np.linalg.norm(a @ pair @ b.T) ** 2 for b in factors[1]] for a in factors[0]]
    )
    if not np.isclose(table.sum(), 1, atol=1e-11, rtol=0):
        raise ArithmeticError("total probability")
    return table


def predict(arm, analyzers=None, *, coupled=True):
    return joint(directions(arm), analyzers, coupled=coupled)
