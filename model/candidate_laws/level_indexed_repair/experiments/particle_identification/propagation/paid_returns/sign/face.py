"""What can three cyclic gateway comparisons determine on the paper's code?"""

from itertools import combinations
from math import cos, pi, sin, sqrt
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
PORTS = run_path(str(HERE.parents[4] / "ports.py"))
GATE = PORTS["GATEWAYS"]
D = 1 / sqrt(5)
Z = np.exp(2j * pi / 3)
TARGET = (3, 4)  # Occupied axes of the weak determinant
BASIS = [s for k in range(6) for s in combinations(range(5), k)]


def axes(d):
    """Three unit vectors with mutual dot product d."""
    z = sqrt((1 + 2*d) / 3)
    r = sqrt(1 - z*z)
    return [np.array([r*cos(t), r*sin(t), z]) for t in (0, 2*pi/3, 4*pi/3)]


def colour(n):
    x, y, z = n
    turn = -1j * np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return (np.eye(3) - np.outer(n, n) + turn) / 2


def weak(m):
    x, y, z = m
    return np.array([[1 + z, x - 1j*y], [x + 1j*y, 1 - z]]) / 2


def pulse(p, q, phase):
    u = np.eye(5, dtype=complex)
    u[:3, :3] += (phase - 1) * p
    u[3:, 3:] += (phase.conjugate() - 1) * q
    return u


def lift(u):
    """Direct exterior powers using every square minor, including the empty one."""
    return np.array([[np.linalg.det(u[np.ix_(s, t)]) if len(s) == len(t) else 0
                      for t in BASIS] for s in BASIS])


def failures(half_turns=True):
    """Linear effects for three tests, each on a fresh copy."""
    ps, qs = list(map(colour, axes(D))), list(map(weak, axes(-D)))
    controls = [pulse(p, q, -1 if half_turns else 1) for p, q in zip(ps, qs, strict=True)]
    for i in range(3):
        prefix = controls[(i-1) % 3] @ controls[(i+1) % 3]
        click = pulse(ps[i], qs[i], Z)
        relative = lift(prefix.conj().T @ click @ prefix)
        identity = np.eye(len(BASIS))
        hit = (identity + Z*relative + (Z*relative) @ (Z*relative)) / 3
        assert np.allclose(hit, hit.conj().T, atol=1e-12, rtol=0)
        assert np.allclose(hit @ hit, hit, atol=1e-12, rtol=0)
        yield identity - hit


def spectrum(values):
    """Independent cyclic-orbit formula for the sum after two half turns."""
    x = sum(v * Z**j for j, v in enumerate(values)) / 3
    return sorted(v * abs(1 - 2*x*Z**(2*j) + (4*x*x - 2*x.conjugate())*Z**j)**2
                  for j, v in enumerate(values))


def check():
    assert GATE == (0, 1, 7)
    assert all(GATE[(i+1) % 3] in PORTS["RINGS"][u] for i, u in enumerate(GATE))
    turns = [np.eye(2) - 2*weak(v) for v in axes(-D)]
    for a, b in combinations(turns, 2):
        dark = (a @ b - b @ a) / 2
        assert np.allclose(dark.conj().T @ dark, 0.8*np.eye(2), atol=1e-12, rtol=0)
        assert abs(np.linalg.det(a @ b) - np.linalg.det(b @ a)) < 1e-12
    s = sqrt(3 + 6*D)
    t = sqrt(3 - 6*D)
    c = [1-D, (2+D-s)/2, (2+D+s)/2]
    w = [(3+t)/2, (3-t)/2]
    result = []
    for turned in (False, True):
        effects = list(failures(turned))
        total = sum(effects)
        for a, b in combinations(effects, 2):
            assert sum(np.linalg.eigvalsh(a + b) < 1e-10) >= 2
        eigen = np.linalg.eigvalsh(total)
        assert np.max(abs(total[:, BASIS.index(TARGET)])) < 1e-12
        assert abs(eigen[0]) < 1e-12
        for indices, values in (([(i, 3, 4) for i in range(3)], c), ([(3,), (4,)], w)):
            rows = [BASIS.index(item) for item in indices]
            block = total[np.ix_(rows, rows)]
            expect = spectrum(values) if turned else sorted(values)
            assert np.allclose(np.linalg.eigvalsh(block), expect, atol=1e-12, rtol=0)
        gap = min(spectrum(c) + spectrum(w)) if turned else min(c+w)
        assert abs(eigen[1] - gap) < 1e-12
        result.append(gap)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    print("Smallest positive eigenvalues, bare and after both turns:", check())
