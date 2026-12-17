"""Compare with immobile qubits and a neutral transmission on separate v4 links."""

import numpy as np

from ..joint_price import bath
from .....dynamics import Sector


def answers():
    """Columns embed a free qubit beside a Bell pair with each possible decoder."""
    unit = np.eye(2)
    left = np.kron(unit.reshape(4, 1), unit)/np.sqrt(2)
    right = left.reshape(2, 2, 2, 2).swapaxes(1, 2).reshape(8, 2)
    return left, right


def limits():
    a, b = answers()
    identity = np.eye(8)
    root, tip = a @ a.T, b @ b.T
    chosen = np.kron(np.diag([1, 0]), root)+np.kron(np.diag([0, 1]), tip)
    route = np.kron(np.eye(2)[::-1], identity)
    home = np.linalg.eigvalsh(root+tip)[-1]
    cut = np.linalg.eigvalsh(2*chosen-np.eye(16)+route)[-1]
    return float(home), float(cut)


def parallel():
    """One neutral word shared coherently by two otherwise vacant rails."""
    wiring = bath.source.waves.wiring(False)
    rails = [bath.source.LEFT[2:4], bath.source.LEFT[4:6]]
    rows = []
    for a, b in rails:
        if not wiring[a, b] == wiring[b, a] > 0:
            raise ValueError("No matching neutral rail")
        trial = Sector([(a, b)], {a: 4, b: 0}, [0])
        if any(trial.electric):
            raise ValueError("The messenger must have zero electric write")
        first = trial.evolve(1)
        marked = first*[-1, 1]
        h = trial.hamiltonian
        rows.append((trial.evolve(1, first), trial.evolve(1, marked), first,
                     h[0, 0], np.vdot(marked, h @ marked)-np.vdot(first, h @ first)))
    # The second, completely empty, rail contributes no phase or price.
    for left, right in zip(*rows, strict=True):
        np.testing.assert_allclose(left, right, rtol=0, atol=1e-14)
    plain, echo, first, energy, work = rows[0]
    return dict(rails=rails, launch=float(energy), phase_work=float(work.real),
                split=float(abs(first[1])**2),
                requested=[float(abs(plain[1])**2), float(abs(echo[0])**2)])


def locked(link):
    """Two home memories. Swap their contents on each charge transfer."""
    if link.shape != (2, 2) or np.linalg.norm(link.conj().T @ link-np.eye(2)) > 1e-12:
        raise ValueError("Invalid memory transport")
    one = np.eye(2)
    swap = np.eye(4).reshape(2, 2, 4).swapaxes(0, 1).reshape(4, 4)
    forward = np.kron(one, link) @ swap
    zero = np.zeros_like(forward)
    flip = np.block([[zero, forward.conj().T], [forward, zero]])
    # The unoccupied register starts in |0>. Keep that value along both paths.
    embed = np.kron(np.diag([1, 0]), np.kron(one, one[:, :1]))
    embed += np.kron(np.diag([0, 1]), np.kron(one[:, :1], one))
    return flip, embed
