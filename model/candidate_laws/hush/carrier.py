"""The resting Hush cell as the echosahedral carrier of the gauge theorems.

At rest every load is 1 (`matter`), so every cell holds one single: three colour singles
and two weak singles, the five-level code H = C^3 + C^2. Hush's charges on them,
(1, 1, 1, 0, -3) thirds of e, are the charge table Q = diag(1/3, 1/3, 1/3, 0, -1) of the
port service. The cell is an echosahedron: twelve ports at the corners of an icosahedron.
An observer pulses port p of a held single by U_p(t) = exp(i t H_p), with H_p the colour
projector along the port's direction minus the weak projector along the twisted direction
(the service of the reciprocal seam cell, `reciprocal_seam_v5.base.cell.port_service`).

The gauge paper's theorem "Twelve answers are the Standard Model algebra" needs four
conditions: the answers D(a) = i sum_p a_p H_p are faithful, reversible and closed, and
every turn of the cell is an answer. Then the algebra is u(1) + su(2) + su(3) and the
pulses generate S(U(3) x U(2)) = (SU(3) x SU(2) x U(1)) / Z_6 on the code. `check`
verifies the four conditions numerically on Hush's resting cell and that the readings an
observer records after the twelve pulses (the expectations of all traceless Hermitian
coordinates of the held single) tell the twelve ports apart.

    python -m model.candidate_laws.hush.carrier
"""

from __future__ import annotations

from itertools import permutations

import numpy as np

from ..reciprocal_seam_v5.base.cell import oriented_cell_frames, port_service
from .matter import LOAD, Q

CODE = [1, 2, 3, 4, 5]  # Hush labels of the singles: three colours, upper weak, lower weak


def _real(span):
    """Real coordinates of anti-Hermitian 5x5 matrices."""
    return np.array([np.concatenate([m.real.ravel(), m.imag.ravel()]) for m in span])


def _rank(span, tol=1e-9):
    return int(np.linalg.matrix_rank(_real(span), tol))


def turns():
    """The sixty rotations of the cell as permutations of its ports, with the rotations of
    the port directions and of the twisted directions."""
    slow, fast = (np.asarray(m.evalf(), dtype=float).T for m in oriented_cell_frames())
    v = slow / np.linalg.norm(slow, axis=1, keepdims=True)
    w = fast / np.linalg.norm(fast, axis=1, keepdims=True)
    out = []
    # a rotation is fixed by the images of two adjacent ports
    a0 = 0
    a1 = int(np.argmax(v @ v[0] * (v @ v[0] < 0.999)))
    for b0, b1 in permutations(range(12), 2):
        if abs(v[b0] @ v[b1] - v[a0] @ v[a1]) > 1e-9:
            continue
        X = np.stack([v[a0], v[a1], np.cross(v[a0], v[a1])])
        Y = np.stack([v[b0], v[b1], np.cross(v[b0], v[b1])])
        R = np.linalg.solve(X, Y).T
        img = R @ v.T
        perm = [int(np.argmin(np.linalg.norm(v - img[:, p], axis=1))) for p in range(12)]
        if np.linalg.norm(v[perm].T - img) > 1e-9:
            continue
        Rw = np.linalg.lstsq(w, w[perm], rcond=None)[0].T
        out.append((perm, R, Rw))
    return out, v, w


def _su2(R):
    """A unitary on the weak levels turning Pauli vectors by R."""
    P = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    M = sum(np.kron(P[i], P[j].conj()) * R[i, j] for i in range(3) for j in range(3))
    vals, vecs = np.linalg.eig(M + np.eye(4))
    u = vecs[:, np.argmax(np.abs(vals))].reshape(2, 2)
    return u / np.sqrt(np.linalg.det(u))


def check():
    H = port_service()
    D = [1j * h for h in H]
    res = {}
    res["charges_match"] = bool(np.allclose(Q[CODE] / 3, [1 / 3, 1 / 3, 1 / 3, 0, -1]) and (LOAD[CODE] == 1).all())
    res["faithful_rank"] = _rank(D)
    res["reversible"] = float(max(np.abs(h - h.conj().T).max() for h in H))
    span = list(D)
    for a in D:
        for b in D:
            span.append(a @ b - b @ a)
    res["closed_dimension"] = _rank(span)
    T, v, w = turns()
    res["turns"] = len(T)
    err = 0.0
    for perm, R, Rw in T:
        U = np.zeros((5, 5), complex)
        U[:3, :3] = R
        U[3:, 3:] = _su2(Rw)
        err = max(err, max(np.abs(U @ H[p] @ U.conj().T - H[perm[p]]).max() for p in range(12)))
    res["turn_error"] = float(err)
    # centre and derived algebra
    C = sum(H)
    res["equal_push"] = np.round(np.diag(C).real, 9).tolist()
    # readings after the pulses: expectations of the 24 traceless Hermitian coordinates
    blades = []
    for a in range(5):
        for b in range(a, 5):
            if a == b and a < 4:
                m = np.zeros((5, 5)); m[a, a], m[a + 1, a + 1] = 1, -1; blades.append(m)
            elif a < b:
                m = np.zeros((5, 5), complex); m[a, b] = 1; blades.append(m + m.T)
                blades.append(1j * (m - m.T))
    seps = {}
    for lab, psi in (("colour single", np.eye(5)[0]), ("mixed single", np.ones(5) / np.sqrt(5))):
        rows = []
        for h in H:
            U = np.eye(5) + (np.exp(1j * np.pi / 6) - 1) * h @ np.linalg.pinv(h) if False else None
            vals, vecs = np.linalg.eigh(h)
            Up = vecs @ np.diag(np.exp(1j * np.pi / 6 * vals)) @ vecs.conj().T
            phi = Up @ psi
            rows.append([float((phi.conj() @ m @ phi).real) for m in blades])
        rows = np.array(rows)
        seps[lab] = int(np.linalg.matrix_rank(rows - rows.mean(0), 1e-9)), float(
            min(np.linalg.norm(rows[i] - rows[j]) for i in range(12) for j in range(i + 1, 12)))
    res["records_separate_ports"] = seps
    return res


if __name__ == "__main__":
    for k, val in check().items():
        print(f"{k}: {val}")
