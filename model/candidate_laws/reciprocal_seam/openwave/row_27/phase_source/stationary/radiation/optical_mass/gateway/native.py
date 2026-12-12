"""Independently check stock routing, port phases and the charged exit word."""

from collections import Counter, deque
from itertools import pairwise
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.held.loop import (
    program as p,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.clock_pair.meter import (
    meter as m,
)


def route(a, b):
    todo = deque([[a]])
    seen = {a}
    while todo:
        path = todo.popleft()
        if path[-1] == b:
            edges = list(pairwise(path))
            return edges + edges[-2::-1]
        for x in p.neighbours(path[-1]):
            if x not in seen:
                seen.add(x)
                todo.append(path + [x])
    raise ValueError("No path")


def opening(x, colour):
    if x[0] % 3 == 1:
        return colour
    return 5 if (x[0] // 3) % 2 == 0 else 1


def exercise(face, choice, parked, colour):
    ring = p.ring(face)
    ring = ring[2 * choice :] + ring[: 2 * choice]
    # L in sublattice x = 1 (mod 3), with its external neighbour R.
    ring = ring[-1:] + ring[:-1]
    left = ring[1]
    (right,) = [x for x in p.neighbours(left) if x not in ring]
    assert left[0] % 3 == 1
    prepare = []
    # Swap whole stocks, never condition on a colour address.
    required = [(x, 5) for x in ring + [right] if x != left]
    if choice:
        required.append((left, 1))
    # Use marked=2 while compiling, and replay on all three colours.
    data = {}

    def act(a, b):
        data[a], data[b] = data.get(b, opening(b, 2)), data.get(a, opening(a, 2))

    for pos, q in required:
        if data.get(pos, opening(pos, 2)) == q:
            continue
        src = next(
            x
            for i in range(-5, 6)
            for j in range(-5, 6)
            for x in [(face[0] * 3 + 3 * i - 1, face[1] * 3 + 3 * j - 1)]
            if x not in ring + [right]
            and data.get(x, opening(x, 2)) == q
            and x not in data
        )
        for a, b in route(pos, src):
            act(a, b)
            prepare.append((a, b))
    assert data.get(left, opening(left, 2)) == (1 if choice else 2)
    assert all(data.get(x, opening(x, 2)) == q for x, q in required)
    arc = list(pairwise(ring[1:] + ring[:1]))
    word = [(ring[0], left)] + arc + arc[-2::-1]
    bridge = [(left, right)] * parked
    flux = Counter()
    data = {}
    for a, b in prepare + bridge + word + bridge + prepare[::-1]:
        assert b in p.neighbours(a)
        op = p.swap_term(
            data.get(a, opening(a, colour)), data.get(b, opening(b, colour))
        )
        data[a], data[b] = op.left, op.right
        flux[p.edge(a, b)] += op.flux * (1 if a < b else -1)
    assert all(q == opening(x, colour) for x, q in data.items())
    assert flux == Counter(p.boundary({face: 4 * (1 - parked)}))
    return len(prepare)


def optics():
    # Physical pulse word including common swap phases.
    vw = m.frames()
    (j, k, angle), basis, sign, _ = m.controls()
    W = tuple(
        a @ b
        for a, b in zip(
            m.pulse_pair(vw, k, angle), m.pulse_pair(vw, j, -angle), strict=True
        )
    )
    D = tuple(
        a @ b @ a.conj().T
        for a, b in zip(W, m.pulse_pair(vw, 0, np.pi / 4), strict=True)
    )
    np.testing.assert_allclose(D[0] @ basis, basis * np.exp(1j * np.pi / 4), atol=1e-13)
    np.testing.assert_allclose(D[1], np.eye(2) * np.exp(-1j * np.pi / 4), atol=1e-13)

    # Logical colour at L (0) or R (1), lower on the other side.
    def local(M):
        y = np.zeros((6, 6), complex)
        y[:3, :3] = M[0]
        y[3:, 3:] = M[1][1, 1] * np.eye(3)
        return y

    return local(D), local(sign), basis


def columns(alpha, link, hand):
    d, z, basis = optics()
    x = np.kron(np.array([[0, np.exp(4j * link)], [np.exp(-4j * link), 0]]), np.eye(3))

    def turn(t):
        return np.eye(6) + np.expm1(-1j * t) * (np.eye(6) - x) / 2

    half = turn(np.pi / 2)
    prep = d @ half
    route = np.diag([np.exp(-1j * alpha)] * 3 + [1] * 3)
    start = np.vstack([basis, np.zeros((3, 2))])
    result = (
        prep.conj().T
        @ route.conj().T
        @ half
        @ z
        @ turn(hand)
        @ z
        @ route
        @ prep
        @ start
    )
    out = np.stack(
        [basis.conj().T @ result[:3], np.exp(4j * link) * basis.conj().T @ result[3:]]
    )
    np.testing.assert_allclose((out[:, 0, 1], out[:, 1, 0]), 0, atol=3e-14)
    return out[:, 0, 0], out[:, 1, 1]
