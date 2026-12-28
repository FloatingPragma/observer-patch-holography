"""Installed cell response and its three contact labels. See PORTS.md."""

import json
from operator import index

import numpy as np

if __package__:
    from .screen import FACES
else:
    from screen import FACES


# Fold's executable port j is vertex LEAN[j] of the oriented boundary packet.
LEAN = (0, 1, 10, 11, 9, 3, 8, 2, 5, 7, 4, 6)
PORTS = tuple(range(12))
OPPOSITE = tuple(LEAN.index(11 - i) for i in LEAN)
GATEWAYS = tuple(LEAN.index(i) for i in FACES[0])


def gateway(side):
    """The port at this end of the contact, in this home's marked chart."""
    k = index(side)
    if not 0 <= k < 3:
        raise ValueError("A home has sides 0, 1 and 2")
    return GATEWAYS[k]


def _rings():
    next_port = [{} for _ in PORTS]
    for face in FACES:
        a, b, c = map(LEAN.index, face)
        for i, j, k in ((a, b, c), (b, c, a), (c, a, b)):
            next_port[i][j] = k
    rings = []
    for row in next_port:
        ring = [min(row)]
        for _ in range(4):
            ring.append(row[ring[-1]])
        if len(set(ring)) != 5 or set(ring) != row.keys() or row[ring[-1]] != ring[0]:
            raise ValueError("Broken oriented link")
        rings.append(tuple(ring))
    return rings


def _coefficients(rings):
    """Integer parts A, B of D = A + phi B, following Fold's instrument."""
    a = np.zeros((12, 13, 13), dtype=np.int64)
    b = np.zeros_like(a)
    for i, ring in enumerate(rings):
        far = tuple(OPPOSITE[j] for j in ring)
        for m, row, step in ((a, ring, 1), (b, far, 2)):
            for j, x in enumerate(row):
                y = row[(j + step) % 5]
                m[i, y, x], m[i, x, y] = 1, -1
        a[i, 12, :12], a[i, :12, 12] = 1, -1
    return a, b


RINGS = _rings()
A, B = _coefficients(RINGS)
A.setflags(write=False)
B.setflags(write=False)


def response(strengths):
    """Numerical evaluation of the installed infinitesimal command."""
    if np.iscomplexobj(strengths):
        raise ValueError("Expected real strengths")
    v = np.asarray(strengths, dtype=float)
    if v.shape != (12,) or not np.isfinite(v).all():
        raise ValueError("Expected twelve finite real strengths")
    return np.einsum("i,ijk->jk", v, A + (1 + np.sqrt(5)) / 2 * B)


def _rank_bound(a, b):
    """A nonzero minor with phi = 4 mod 11 is nonzero over the reals."""
    rows = (a + 4 * b).reshape(len(a), -1) % 11
    pivots = {}
    for row in rows:
        for j, pivot in pivots.items():
            row = (row - row[j] * pivot) % 11
        nz = np.flatnonzero(row)
        if len(nz):
            j = nz[0]
            pivots[j] = row * pow(int(row[j]), -1, 11) % 11
    return len(pivots)


def _check_brackets():
    # [D_i, D_j] = D(first twelve entries of column j of D_i).
    # Evaluate both integer coefficients using phi² = 1 + phi.
    p, q = A.reshape(12, -1), B.reshape(12, -1)
    for x, y in zip(A, B):
        u, v = x[:12, :12].T, y[:12, :12].T
        z = y @ B - B @ y
        c0 = x @ A - A @ x + z
        c1 = x @ B - B @ x + y @ A - A @ y + z
        assert np.array_equal(c0.reshape(12, -1), u @ p + v @ q)
        assert np.array_equal(c1.reshape(12, -1), u @ q + v @ p + v @ q)


def _check_turns():
    pulses = []
    for i, ring in enumerate(RINGS):
        g = list(PORTS)
        for j, k in zip(ring, ring[1:] + ring[:1]):
            g[j], g[OPPOSITE[j]] = k, OPPOSITE[k]
        shift = np.eye(13, dtype=np.int64)[:, [*g, 12]]
        square = shift @ shift
        assert np.array_equal(A[OPPOSITE[i]] - A[i], shift.T - shift)
        assert np.array_equal(B[OPPOSITE[i]] - B[i], square.T - square)
        pulses.append(tuple(g))
    turns = {PORTS}
    for _ in range(3):
        turns |= {tuple(g[i] for i in t) for g in pulses for t in turns}
    faces = {(i, j, k) for i, r in enumerate(RINGS) for j, k in zip(r, r[1:] + r[:1])}
    assert len(turns) == len(faces) == 60
    assert {tuple(g[i] for i in GATEWAYS) for g in turns} == faces
    for g in turns:
        assert {(g[i], g[j], g[k]) for i, j, k in faces} == faces
        perm = [*g, 12]
        for part in (A, B):
            assert np.array_equal(part[list(g)][:, perm][:, :, perm], part)
    return len(turns)


def run():
    if not __debug__:
        raise RuntimeError("Run port checks with assertions enabled")
    rank = _rank_bound(A, B)
    assert rank == 12 and all(np.array_equal(t, -t.swapaxes(1, 2)) for t in (A, B))
    _check_brackets()
    turns = _check_turns()
    ports = [gateway(i) for i in range(3)]
    gateway_rank = _rank_bound(A[ports], B[ports])
    # Duplicate a non-gateway command. Every gateway still acts identically.
    rival = list(PORTS)
    rival[11] = 10
    assert all(rival[i] == i for i in ports)
    control_rank = _rank_bound(A[rival], B[rival])
    assert gateway_rank == 3 and control_rank == 11
    return dict(
        rank=rank,
        brackets=144,
        properTurns=turns,
        gatewayPorts=ports,
        gatewayRank=gateway_rank,
        controlRank=control_rank,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
