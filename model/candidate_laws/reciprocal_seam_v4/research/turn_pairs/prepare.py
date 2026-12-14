"""Prepare the reference by ordered two-mode rotations from a sharp rail filling."""

import numpy as np

from ...dynamics import RATE
from . import law, many

ROUNDS = 16


def frame(h, rounds=ROUNDS):
    """Approximate the two spectral signs by an odd polynomial with a fixed cap."""
    n = len(h)//2
    eye = np.eye(2*n)
    x = h/(4*RATE)
    for _ in range(rounds):
        x = x @ (3*eye-x @ x)/2
    columns = (eye-x)[:, n:]
    q, r = np.linalg.qr(columns, mode="complete")
    if min(abs(np.diag(r))) < .5:
        raise ValueError("The chosen rail lost the occupied subspace")
    return np.roll(q, n, axis=1)


def compile_frame(u):
    """Eliminate rows with adjacent determinant-one rotations."""
    x = u.copy()
    gates = []
    for j in range(len(x)):
        for i in range(len(x)-2, j-1, -1):
            a, b = x[i:i+2, j]
            if abs(b) < 1e-15:
                continue
            r = np.hypot(abs(a), abs(b))
            g = np.array([[a.conjugate(), b.conjugate()], [-b, a]])/r
            x[i:i+2] = g @ x[i:i+2]
            gates.append((i, g.conj().T))
    if np.linalg.norm(x-np.diag(np.diag(x))) > 1e-11:
        raise ValueError("Frame compilation lost a column")
    return np.diag(x), gates[::-1]


def block(p):
    h = law.operator(p)
    n = len(h)//2
    e, u = np.linalg.eigh(h)
    lower = u[:, :n]
    ideal = lower @ lower.conj().T
    # The spectral calculation above audits the result. The launch uses h alone.
    phase, gates = compile_frame(frame(h))
    y = np.diag(phase)[:, n:].copy()
    for j, g in gates:
        y[j:j+2] = g @ y[j:j+2]
    p0 = y @ y.conj().T
    sharp = float(np.trace(h[n:, n:]).real)
    rotated = float(np.trace(p0 @ h).real)
    overlap = np.linalg.svd(lower[n:], compute_uv=False)**2
    return dict(rotations=len(gates), sharp=sharp, rotated=rotated,
                work=rotated-sharp, missed=float(n-sum(overlap)),
                log_overlap=float(np.sum(np.log10(overlap))),
                residual=float(np.linalg.norm(p0-ideal)),
                cost_error=float(abs(rotated-sum(e[:n]))))


def survey():
    rows = [block(p) for p in law.grid()]
    sums = {k: sum(row[k] for row in rows) for k in
            ("rotations", "sharp", "rotated", "work", "missed", "log_overlap")}
    return dict(**sums, residual=max(row["residual"] for row in rows),
                cost_error=max(row["cost_error"] for row in rows))


def occupied_replay():
    """Execute the actual many-seat rotations, including pairs of full slots."""
    h = many.pair_of_sites()
    # Group rails before compiling. Apply the comparison on the chosen four inputs.
    ix = [0, 1, 4, 5, 2, 3, 6, 7]
    h = h[np.ix_(ix, ix)]
    y = many.lift(h, 4)
    words = many.basis(8, 4)
    ids = {w: i for i, w in enumerate(words)}
    vector = np.zeros(len(words), complex)
    vector[-1] = 1.
    _, gates = compile_frame(frame(h))
    costs = [float(y[-1, -1].real)]
    for i, g in gates:
        for j, w in enumerate(words):
            if i in w and i+1 not in w:
                k = ids[tuple(sorted(set(w) ^ {i, i+1}))]
                vector[[j, k]] = g @ vector[[j, k]]
        costs.append(float(np.vdot(vector, y @ vector).real))
    e, v = np.linalg.eigh(y)
    return dict(banks=costs, changes=np.diff(costs).tolist(),
                success=float(abs(np.vdot(v[:, 0], vector))**2),
                excess=float(costs[-1]-e[0]))
