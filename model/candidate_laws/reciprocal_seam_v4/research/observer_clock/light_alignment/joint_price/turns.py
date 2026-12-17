"""Try to imitate a spatial turn using paid face writes and one phase pulse."""

import json
from math import pi

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import lsmr

from . import bath
from ..pair_source import loops, pulse

TERMS = 32


def circuit(chart, face, home, other):
    """Check a full directed cycle from either occupied endpoint."""
    route = {}
    for seam, sign in chart.curl[face].items():
        a, b = chart.seams[seam][::sign]
        if a in route:
            raise ValueError("Not a single outgoing direction")
        route[a] = b
    if not set(home) <= set(route) or set(other) & set(route):
        raise ValueError("Another charge could block the rotation")
    for start in home:
        pos = start
        for n in range(len(route)):
            pos = route[pos]
            if (pos == start) != (n+1 == len(route)):
                raise ValueError("The charge did not complete exactly one circuit")
    return route


def symplectic(e1, p1, e2, p2, b):
    """Recover the commutator phase from the two measured electric and flux shifts."""
    def potential(e):
        v = lsmr(b, e, atol=1e-14, btol=1e-14)[0]
        if np.linalg.norm(b @ v-e) > 1e-10:
            raise ValueError("Nontransverse pulse")
        return v

    return 2*bath.CHI*(potential(e1) @ p2 - potential(e2) @ p1)


def work(e, p, b):
    """Even part of the mean price under a displacement and its inverse."""
    # W(K) = integral from 0 to 1 of (1-t(1-t)K)^-1 dt.
    u, v = e.copy(), p.copy()
    value = 0.
    for n in range(TERMS):
        value += e @ (u-b @ v)+p @ v
        rate = (n+1)/(2*(2*n+3))
        u = rate*(b @ (b.T @ u))
        v = rate*(b.T @ (b @ v))
    bare = bath.CHI*(e @ (e-b @ p)+p @ p)
    return float(bath.CHI*value), float(1.5*bare/3**TERMS)


def trial(chart, curl, area, side):
    home = bath.LINKS[side]
    active = chart.index[tuple(sorted(home))]
    f, g = sorted(curl[active].nonzero()[1])
    other = bath.LINKS[1-side]
    first = circuit(chart, f, home, other)
    second = circuit(chart, g, home, other)
    seam = min(set(chart.curl[f])-set(chart.curl[g]))
    j = bath.J*(1-2*side)
    angle = pi/(j*chart.curl[f][seam])
    b = bath.H*curl @ diags(1/np.sqrt(area))
    e1, e2 = (j*curl[:, i].toarray().ravel().astype(float) for i in (f, g))
    p1 = np.zeros_like(area)
    p2 = angle/(2*bath.CHI)*b[seam].toarray().ravel()
    phase = symplectic(e1, p1, e2, p2, b)
    return (dict(home=home, faces=[int(f), int(g)], sizes=[len(first), len(second)],
                 phase_link=chart.seams[seam], commutator=phase,
                 first=work(e1, p1, b), second=work(e2, p2, b),
                 phase_only=work(np.zeros_like(e2), p2, b)),
            (seam, angle, e1, p1, e2, p2, b))


def doublet(link):
    """Transport a two-state label with the exchange. Compare with a stored label."""
    ident = np.eye(2)
    if link.shape != (2, 2) or np.linalg.norm(link.conj().T @ link-ident) > 1e-12:
        raise ValueError("Invalid two-state transport")
    root = np.diag([1., 0.])
    tip = ident-root
    change = np.kron(root, ident)+np.kron(tip, link)
    flip = np.kron(np.array([[0, 1], [1, 0]]), ident)
    swaps = change @ flip @ change.conj().T
    turns = [change @ np.kron(ident, axis) @ change.conj().T
             for axis in (1j*ident[::-1], 1j*(root-tip))]
    return change, swaps, turns


def compare():
    chart, _, _ = loops.geometry()
    curl, area = pulse.faces(chart)
    pulse.certificate(chart, curl)
    return dict(manifest_sha256=bath.source.waves.step.PIN,
                dark_floor=pi/20, controls=[trial(chart, curl, area, i)[0] for i in (0, 1)])


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2, allow_nan=False))
