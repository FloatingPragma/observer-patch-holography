"""Full colouring of two probe outputs on adjacent SU(3) squares.

Independent numerical check of colour_returns.py. The two kicks are
simultaneous. Keep both output bits, both reference colours and both probe
colours until the final sum. No centre selection or commutator is used.
"""

import json
from itertools import product
from math import pi

import numpy as np


def dagger(a):
    return a.conj().swapaxes(-1, -2)


def tensor(a, b):
    return np.einsum("...ij,...kl->...ikjl", a, b).reshape(
        np.broadcast_shapes(a.shape[:-2], b.shape[:-2]) + (9, 9)
    )


def generators():
    """Eight generators with tr(t_a t_b) = delta_ab/2."""
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        for phase in (1, 1j):
            g = np.zeros((3, 3), complex)
            g[i, j] = phase / 2
            g[j, i] = phase.conjugate() / 2
            yield g
    yield np.diag([1, -1, 0]) / 2
    yield np.diag([1, 1, -2]) / np.sqrt(12)


def shared_rotation(dual_a, dual_b, x):
    eye = np.eye(3)
    c = np.zeros((9, 9), complex)
    for g in generators():
        s = tensor(-g.conj() if dual_a else g, eye) + tensor(
            eye, -g.conj() if dual_b else g
        )
        c += s @ s
    eig, v = np.linalg.eigh(c)
    return (v * np.exp(-1j * x * eig * 3 / 4)) @ dagger(v)


def quadrature():
    """Centre times qutrit shifts and phases. Exact for this contraction.

    After gauge fixing the shared edge, the two other paths are independent
    Haar matrices. Per path, the intensity has at most one U and one U*,
    and the detector adds at most one further entry of either sense.
    Centre averaging removes unmatched terms. These nine orthogonal
    unitaries with three phases integrate every remaining (1,1) monomial.
    """
    z = np.exp(2j * pi / 3)
    return np.stack(
        [
            z**c * np.roll(np.diag(z ** (j * np.arange(3))), i, axis=0)
            for c, i, j in product(range(3), repeat=3)
        ]
    )


def strip(x, angle_a=pi / 4, angle_b=pi / 4, frame=None):
    """Use phase x per fundamental link. Return mass and plus probability."""
    group = quadrature()
    a, b = group[:, None], group[None, :]
    if frame is not None:
        a, b = a @ frame, dagger(frame) @ b
    detector = np.trace(a @ b, axis1=-2, axis2=-1).real / 3
    eye = np.eye(3)
    empty = np.eye(9)
    intensity = np.zeros(detector.shape)
    ca, cb = np.cos([angle_a, angle_b])
    sa, sb = np.sin([angle_a, angle_b])
    # Before gauge fixing, the loops are A G and G* B. Evolve G on
    # its two representation indices, then evaluate at G=I. An inverse
    # entry places its representation index on the opposite side.
    for reverse_a, reverse_b in product((False, True), repeat=2):
        u = dagger(a) if reverse_a else a
        v = dagger(b) if reverse_b else b
        rotation = shared_rotation(reverse_a, not reverse_b, x).reshape(3, 3, 3, 3)
        if reverse_a:
            rotation = rotation.swapaxes(0, 2)
        if not reverse_b:
            rotation = rotation.swapaxes(1, 3)
        both = (
            tensor(eye if reverse_a else u, v if reverse_b else eye)
            @ rotation.reshape(9, 9)
            @ tensor(u if reverse_a else eye, eye if reverse_b else v)
        )
        # Four and six private-plus-unpaired fundamental factors.
        phi = (
            ca * cb * empty
            + 1j
            * np.exp(-4j * x)
            * (sa * cb * tensor(u, eye) + ca * sb * tensor(eye, v))
            - sa * sb * np.exp(-6j * x) * both
        )
        # 1/sqrt(6) for each route bit and singlet. Each row and
        # column of phi corresponds to a distinct pair of colours.
        intensity += np.sum(np.abs(phi) ** 2, axis=(-1, -2)) / 36
    return float(np.mean(intensity)), float(np.mean(intensity * (1 + detector) / 2))


def return_probability(x):
    # A single fundamental times its dual on the shared edge, with
    # maximally mixed endpoints after contracting the private paths.
    return float(abs(np.trace(shared_rotation(False, True, x)) / 9) ** 2)


def report():
    checks = {}
    for name, x, a, b in [
        ("maximum", pi / 6, pi / 4, pi / 4),
        ("reversed", pi / 6, -pi / 4, pi / 4),
        ("omitted", pi / 6, 0, pi / 4),
        ("coincident", 0, pi / 4, pi / 4),
        ("half_height", pi / 12, pi / 4, pi / 4),
    ]:
        mass, p = strip(x, a, b)
        checks[name] = {
            "phase": x,
            "first": a,
            "second": b,
            "total": round(mass, 14),
            "plus": round(p, 14),
        }
    return {
        "source": "Finite quadrature of complete colour intensities on the retained links.",
        "strip": checks,
        "character_return_at_4pi_over_9": round(return_probability(4 * pi / 9), 14),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
