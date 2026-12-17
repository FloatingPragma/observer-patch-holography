"""Reduce a one-charge unitary to scheduled visits and additive voltages."""

import numpy as np


def commands(unitary):
    """Emit the diagonal phases, then undo the row operations in reverse order."""
    a = np.array(unitary, dtype=complex, copy=True)
    if a.ndim != 2 or not a.size or a.shape[0] != a.shape[1]:
        raise ValueError("Expected a square array")
    n = len(a)
    rotations = []
    for j in range(n-1):
        for i in range(n-2, j-1, -1):
            x, y = a[i:i+2, j]
            phase = np.angle([x, y])
            theta = np.arctan2(abs(y), abs(x))
            c, s = np.cos(theta), np.sin(theta)
            a[i:i+2] = np.array([[c, s], [-s, c]]) @ (np.exp(-1j*phase[:, None])*a[i:i+2])
            rotations.append((i, theta, phase))
    diagonal = np.angle(np.diag(a))
    if np.linalg.norm(a-np.diag(np.exp(1j*diagonal))) > 1e-10:
        raise ValueError("Expected a unitary release")
    return diagonal, rotations[::-1]


def execute(line, schedule, longer=False):
    """Apply the same pulses to a whole sector. Neither minors nor signs enter."""
    diagonal, turns = schedule
    if len(diagonal) != line.size or any(t < c for t, (_, c) in
                                        zip(line.total, line.profile[1:-1], strict=True)):
        raise ValueError("The release needs a fully funded path of the same size")
    result = line.phase(diagonal)
    for i, theta, phase in turns:
        result = line.rotate(i, theta, longer=longer) @ result
        result = np.exp(1j*(line.flags[:, i:i+2] @ phase))[:, None]*result
    return result


def audit(unitary, line):
    """Independent check of every occupied transition."""
    actual = execute(line, commands(unitary))
    target = np.array([[np.linalg.det(unitary[np.ix_(dest, src)]) for src in line.words]
                       for dest in line.words])
    changed = execute(line, commands(unitary), longer=True)
    return dict(error=float(np.max(abs(actual-target))),
                defect=float(np.max(abs(actual.conj().T @ actual-np.eye(len(actual))))),
                changed=float(np.max(np.sum(abs(abs(actual)**2-abs(changed)**2), axis=0))/2))
