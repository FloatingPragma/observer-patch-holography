"""Return of a charged stock, with live face evolution between complete tours."""

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from .....electric import swap_term
from ....row_26.vacuum_release.boundary import KAPPA
from ..atlas import require, rim

TAGS = {-3: 5, 1: 1, 0: 0}
COMPENSATORS = {-3: (1, 1, 1), 1: (1, 1, -3), 0: (0, 0, 0)}
STATIONS = {4: 14, 9: 57, 43: 53, 21: 228}


def route(det, face):
    owners = [u for u, _ in rim(det.s, face)]
    require(len(owners) == 6, "Use identical six-contact hands")
    a = STATIONS.get(face, min(owners))
    j = owners.index(a)
    turn = owners[j:] + owners[:j]
    (b,) = set(int(i) for i in det.s.g[a]) - set(turn)
    return turn, b


def pulse(det, face, tag, park, orientation):
    """Independently verify the loop and the inactive arm with native swaps."""
    ring, b = route(det, face)
    a = ring[0]
    label = {i: 4 for i in ring + [b]}
    label[a] = TAGS[tag]
    original = label.copy()
    current = np.zeros(det.ch.S)

    def swap(u, v):
        w = swap_term(label[u], label[v])
        label[u], label[v] = w.left, w.right
        current[det.idx[tuple(sorted((u, v)))]] += w.flux * (1 if u < v else -1)

    if park:
        swap(a, b)
    split = current.copy()
    if orientation:
        walk = ring + [a]
        if orientation == -1:
            walk.reverse()
        for u, v in zip(walk, walk[1:]):
            swap(u, v)
    kick = current - split
    if park:
        swap(a, b)
    require(
        label == original and np.array_equal(current, kick), "Unreturned stock or flux"
    )
    target = det.ch.C[:, det.faces[face]].toarray().ravel()
    require(
        np.array_equal(kick, (-tag * orientation * (not park)) * target),
        "Unexpected current",
    )
    return split, kick


class Modes:
    """Transverse c5 modes and separate minimum electric backgrounds."""

    def __init__(self, det):
        ch = det.ch
        a = ch.area("corners")
        lam, u = eigh((ch.C.T @ ch.C).toarray() / np.sqrt(a[:, None] * a[None, :]))
        require(
            abs(lam[0]) < 1e-9 < lam[1] and lam[-1] <= 9 + 1e-10, "Changed spectrum"
        )
        self.lam = lam[1:]
        self.theta = np.arccos(1 - self.lam / 18)
        self.omega = np.sqrt(self.lam * (1 - self.lam / 36))
        self.faces = u[:, 1:] / np.sqrt(a[:, None])
        self.factor = np.sqrt(2 * KAPPA * self.lam * self.omega)
        i = np.arange(ch.S)
        self.D = coo_matrix(
            (
                np.r_[np.ones(ch.S), -np.ones(ch.S)],
                (np.r_[ch.seam_a, ch.seam_b], np.r_[i, i]),
            ),
            shape=(ch.owners, ch.S),
        ).tocsr()[1:]
        self.solve = splu((self.D @ self.D.T).tocsc())
        self.owners = ch.owners

    def background(self, owner, q):
        source = np.zeros(self.owners)
        source[owner] = q
        source[[3583, 3582, 3579]] = COMPENSATORS[q]
        require(source.sum() == 0, "Unbalanced preparation")
        return self.D.T @ self.solve.solve(source[1:])

    def signals(self, det, face, tag):
        ring, b = route(det, face)
        for orient in (-1, 0, 1):
            split, blank = pulse(det, face, tag, True, orient)
            _, kick = pulse(det, face, tag, False, orient)
            require(not any(blank), "Parked tag moved")
        left, right = self.background(ring[0], tag), self.background(b, tag)
        np.testing.assert_allclose(self.D @ (left + split - right), 0, atol=1e-10)

        def displacement(y):
            x = det.ch.C.T @ y
            support = np.flatnonzero(x)
            return (x[support] @ self.faces[support]) / self.factor

        eta = displacement(kick)
        d = displacement(split)
        lam = self.lam
        mass = self.faces[det.faces[face]] ** 2
        np.testing.assert_allclose(
            eta**2, (tag * tag / (2 * KAPPA)) * mass * lam / self.omega, atol=1e-11
        )
        scalar = (right @ right - left @ left) / (6 * KAPPA)
        return eta, d, scalar


def amplitude(n, spacing, sign, modes, signal):
    """Material coherence with all oscillator outcomes retained.
    Column order is zero tour, first forward, first backward.
    """
    eta, d, static = signal
    rot = np.exp(-1j * spacing * modes.theta)
    active = np.zeros_like(rot)
    parked = d.copy()
    phase = 0.0
    z = []
    for j in range(n):
        returned = parked - d
        ref = np.exp(1j * (-d @ parked.imag + static * spacing * j))

        def compare(arm):
            displacement = arm * active
            visibility = np.exp(-0.5 * np.sum(abs(displacement - returned) ** 2))
            relative = arm**2 * phase + np.imag(np.vdot(returned, displacement))
            return ref * visibility * np.exp(1j * relative)

        z.append([compare(r) for r in (0, 1, -1)])
        kick = eta * (sign**j)
        # Weyl phase of the next kick, then the intervening free returns.
        phase -= kick @ active.imag
        active = (active + kick) * rot
        parked = parked * rot
    return np.array(z)


def secular(modes, signal, spacing, sign):
    """Secular phase per completed tour, with the phase convention of amplitude()."""
    return float(
        0.5
        * signal[0] ** 2
        @ (1 / np.tan((modes.theta * spacing + (sign < 0) * np.pi) / 2))
    )
