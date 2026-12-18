"""Chime's local five-mode monitor. See PORTS.md for the exact argument and scope."""

from itertools import combinations
import json
from math import log, pi, sqrt

import numpy as np


def _frame(g):
    # Registered order of model/executable_model/carrier.py CELL_SEAMS.
    a = np.array(
        [
            [0, 1, g],
            [1, g, 0],
            [-1, -g, 0],
            [0, -1, -g],
            [1, -g, 0],
            [g, 0, 1],
            [-g, 0, -1],
            [-1, g, 0],
            [0, 1, -g],
            [g, 0, -1],
            [-g, 0, 1],
            [0, -1, g],
        ],
        dtype=float,
    )
    return a / sqrt(1 + g * g)


N = _frame((1 + sqrt(5)) / 2)
M = _frame((1 - sqrt(5)) / 2)
OPPOSITE = (N @ N.T).argmin(axis=1)
IDENTITY = np.eye(5)


def _rays(n, m):
    x, y, z = n
    cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    u, v, w = m
    p, q = np.zeros((2, 5, 5), complex)
    p[:3, :3] = (np.eye(3) - np.outer(n, n) - 1j * cross) / 2
    q[3:, 3:] = np.array([[1 + w, u - 1j * v], [u + 1j * v, 1 - w]]) / 2
    return p, q


P, Q = np.array([_rays(n, m) for n, m in zip(N, M)]).transpose(1, 0, 2, 3)
H = P - Q


def drive(settings):
    """Expose the five-mode monitor to twelve real integrated strengths at once."""
    a = np.asarray(settings)
    if a.shape != (12,) or not np.isrealobj(a) or not np.isfinite(a).all():
        raise ValueError("twelve finite real port settings required")
    eigenvalues, basis = np.linalg.eigh(np.einsum("p,pij->ij", a, H))
    return (basis * np.exp(1j * eigenvalues)) @ basis.conj().T


def pulse(port, angle):
    """One port's unitary exp(i angle H_port)."""
    if not 0 <= port < 12:
        raise ValueError("port must be in 0..11")
    a = np.expm1(1j * angle)
    return IDENTITY + a * P[port] + a.conjugate() * Q[port]


def sharp_record(projectors, rho):
    """Unnormalized branches of a complete sharp measurement, including zero branches."""
    family = np.asarray(projectors)
    if (
        not np.allclose(family.sum(0), np.eye(len(rho)), rtol=0, atol=1e-12)
        or not np.allclose(family.conj().swapaxes(-2, -1), family, rtol=0, atol=1e-12)
        or not np.allclose(family @ family, family, rtol=0, atol=1e-12)
    ):
        raise ValueError("a complete family of sharp projectors is required")
    return family @ rho @ family


def _ramsey(u, rho):
    # Start path in |+X>, pulse its second arm, read Y sharply, keep both answers.
    joint = np.block([[rho, rho @ u.conj().T], [u @ rho, u @ rho @ u.conj().T]]) / 2
    plus = np.kron(np.array([[1, -1j], [1j, 1]]) / 2, IDENTITY)
    branches = sharp_record([plus, np.eye(10) - plus], joint)
    return float(np.trace(branches[0]).real)


def signal(port, angle):
    """Probability of +Y after coupling one scalar phase to a matched positive ray."""
    return float(np.clip(_ramsey(pulse(port, angle), P[port]), 0, 1))


def _check(a, b):
    np.testing.assert_allclose(a, b, atol=2e-12, rtol=0)


def _algebra():
    _check(P @ P, P)
    _check(Q @ Q, Q)
    _check(H.conj().transpose(0, 2, 1), H)
    _check(H.sum(0), np.diag([4, 4, 4, -6, -6]))
    _check(drive(np.arange(12)) @ drive(-np.arange(12)), IDENTITY)
    for p in range(12):
        _check(drive(np.eye(12)[p] * pi / 2), pulse(p, pi / 2))
    flat = H.reshape(12, 25)
    gram = (flat.conj() @ flat.T).real
    _check(
        gram, (4 * np.ones((12, 12)) + 6 * np.eye(12) - 4 * np.eye(12)[OPPOSITE]) / 5
    )
    _check(np.linalg.eigvalsh(gram), [0.4] * 5 + [2] * 6 + [10])
    comm = np.array(
        [1j * (H[a] @ H[b] - H[b] @ H[a]) for a, b in combinations(range(12), 2)]
    ).reshape(66, 25)
    coefficients = np.linalg.solve(gram, (flat.conj() @ comm.T).real)
    _check(coefficients.T @ flat, comm)
    _check(np.linalg.matrix_rank(coefficients, tol=1e-10), 11)

    # Match pulse words against all port images. Check incidence and handedness.
    generators = []
    for a, b in enumerate(OPPOSITE):
        turn = pulse(b, -2 * pi / 5) @ pulse(a, 2 * pi / 5)
        _check(turn.conj().T @ turn, IDENTITY)
        changed = turn @ H @ turn.conj().T
        perm = np.linalg.norm(changed[:, None] - H, axis=(-1, -2)).argmin(axis=1)
        _check(changed, H[perm])
        _check(N[perm] @ N[perm].T, N @ N.T)
        _check(np.linalg.det(N[perm].T @ N / 4), 1)
        generators.append(perm)
    group = {tuple(range(12))}
    todo = list(group)
    while todo:
        current = list(todo.pop())
        for perm in generators:
            word = tuple(perm[current])
            if word not in group:
                group.add(word)
                todo.append(word)
    _check(len(group), 60)
    _check(len({word[0] for word in group}), 12)
    return dict(
        trace_gram_spectrum=[0.4] * 5 + [2] * 6 + [10],
        bracket_rank=11,
        brackets_checked=len(comm),
        inner_rotations=len(group),
        fixed_lines=1,
    )


def _records():
    """Sharp reports on a pair of three-load registers and the local path meter."""
    # Check all matrix units on the idle five-mode monitor in every load sector.
    flags = np.array([np.diag(row) for row in np.eye(9)])
    reports = np.kron(flags, IDENTITY)
    _check(reports.sum(0), np.eye(45))
    # Each column is a basis vector in a certain subspace. Identity there fixes
    # every matrix unit |j><k| in that block, including off-diagonal coherences.
    for i in range(9):
        basis = np.eye(45)[:, 5 * i : 5 * (i + 1)]
        _check(reports @ basis, np.eye(9)[i, :, None, None] * basis)
    # Coarse public event "first load is 1": refine into its three disjoint reports.
    v = np.arange(1, 46, dtype=float)
    rho = np.outer(v, v) / (v @ v)
    weights = np.trace(sharp_record(reports, rho), axis1=1, axis2=2)
    coarse = np.kron(np.diag([0, 1, 0]), np.eye(15))
    _check(weights[3:6].sum(), np.trace(coarse @ rho))
    _check(weights.sum(), 1)
    # An entangled witness for no signalling, unread dephasing and conditional repetition.
    v = np.array([[1, 1j, 0, 0, 0], [0, 1, 1j, 0, 0]], complex).ravel() / 2
    rho = np.outer(v, v.conj())
    path = np.kron(np.array([[1, -1j], [1j, 1]]) / 2, IDENTITY)
    family = [path, np.eye(10) - path]
    branches = sharp_record(family, rho)
    weights = np.trace(branches, axis1=1, axis2=2).real
    _check(weights.sum(), 1)
    for k, branch in enumerate(branches):
        _check(weights[k], np.trace(rho @ family[k]))
        _check(sharp_record(family, branch)[k], branch)

    def remote(r):
        return np.trace(r.reshape(2, 5, 2, 5), axis1=0, axis2=2)

    _check(remote(branches.sum(0)), remote(rho))
    # A hidden phase kick preserves the reported path but changes the certain state.
    kick = np.kron(np.eye(2), np.diag([-1, 1, 1, 1, 1]))
    certain = branches[0] / weights[0]
    kicked = kick @ certain @ kick
    _check(np.trace(kicked @ path), 1)
    fidelity = float(np.trace(certain @ kicked).real)
    if fidelity > 0.99:
        raise AssertionError("phase control failed")
    return dict(
        load_labels=9,
        path_weights=weights.tolist(),
        unread_remote_preserved=True,
        certain_state_return=1.0,
        hidden_kick_return=fidelity,
    )


def _tomography():
    # First post-seal write on matched replicas. The pulse sign and ray are independent.
    probabilities = np.array(
        [
            [
                [
                    [_ramsey(pulse(p, t), ray) for t in (pi / 2, -pi / 2)]
                    for ray in (P[q], Q[q])
                ]
                for q in range(12)
            ]
            for p in range(12)
        ]
    )

    def contrast(rates):
        d = rates[..., 0] - rates[..., 1]
        return d[..., 0] - d[..., 1]

    _check(contrast(probabilities), np.einsum("pij,qji->pq", H, H))
    # Muted final port, identical detector. Unaffected settings reuse their readings.
    muted = probabilities.copy()
    muted[11] = [
        [[_ramsey(IDENTITY, ray)] * 2 for ray in (P[q], Q[q])] for q in range(12)
    ]
    _check(np.linalg.matrix_rank(contrast(muted), tol=1e-10), 11)
    shots, seed = 2**18, 20261218
    rng = np.random.default_rng(seed)
    counts = rng.binomial(shots, probabilities.clip(0, 1))
    control = counts.copy()
    control[11] = rng.binomial(shots, muted[11].clip(0, 1))
    # Hoeffding simultaneously over all distinct estimated rates, then Weyl.
    error = 48 * sqrt(log(2 * (counts.size + control[11].size) / 0.001) / (2 * shots))

    def weakest(x):
        return float(np.linalg.svd(contrast(x / shots), compute_uv=False)[-1])

    if not weakest(control) < error < weakest(counts):
        raise AssertionError("rank or control inconclusive")
    return dict(
        seed=seed,
        shots_per_setting=shots,
        plus_counts=counts.tolist(),
        muted_port_11_counts=control[11].tolist(),
        sigma_min=weakest(counts),
        muted_sigma_min=weakest(control),
        simultaneous_999_bound=error,
        rank_lower_bound=12,
        exact_muted_rank=11,
    )


def audit(settlement=None):
    """With no seal supplied this is a standalone one-cell calibration."""
    if settlement is not None and settlement.get("cell") != 0:
        raise ValueError("this audit is for observer 0")
    return dict(
        observer=0,
        settlement=settlement,
        write_after_seal=1 if settlement else None,
        algebra=_algebra(),
        records=_records(),
        tomography=_tomography(),
    )


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2, allow_nan=False))
