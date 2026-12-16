"""A phase on each real leg. Reflections do not increment the counter."""

from dataclasses import dataclass

import numpy as np

from .. import transport


def coupled(ports, k, *, endpoint=False, reverse=False):
    """Multiply a real step from column j into row i by its measured phase."""
    q = ports.operator()
    if reverse:
        q = q.conj().T
    q = q.tocoo()
    n = len(ports.reports)
    displacement = ports.positions[q.col % n]-ports.positions[q.row % n]
    sign = 1 if endpoint else 1-2*(q.row//n % 2)
    q.data *= np.exp(1j*sign*(displacement @ k))
    return q.tocsr()


def constant(ports):
    n = len(ports.targets)
    return np.kron(np.eye(2), np.ones((n, 1))/np.sqrt(n))


def ruler(ports):
    """Check all slopes against the compression on the resting charge."""
    n = len(ports.reports)
    counts = np.sum(ports.targets[:n] < n, axis=0)
    d = ports.directions
    gram = d.T @ ((ports.weights*counts/(2*n))[:, None]*d)
    q = ports.operator().tocoo()
    offsets = ports.positions[q.col % n]-ports.positions[q.row % n]
    s = constant(ports)
    for i, row in enumerate(gram):
        derivative = q.copy()
        derivative.data *= 1j*offsets[:, i]*(1-2*(q.row//n % 2))
        expected = -1j*np.einsum("i,ijk->jk", row, transport.AXES)
        np.testing.assert_allclose(s.conj().T @ (derivative @ s), expected,
                                   atol=1e-12, rtol=0)
    if np.linalg.eigvalsh(gram)[0] <= 0:
        raise ValueError("A bearing is missing from the phase comparison")
    return gram


@dataclass
class Plane:
    rate: float
    next_rate: float
    overlap: np.ndarray
    read_a: np.ndarray
    read_b: np.ndarray
    # Matrix from the A frame to the B frame in the two lowest modes.
    transfer: np.ndarray
    spectators: tuple

    def summary(self):
        return dict(rate=self.rate, next_rate=self.next_rate, overlap=self.overlap)

    def generator(self, bias):
        return np.block([[-bias*np.eye(2), self.transfer.conj().T],
                         [self.transfer, bias*np.eye(2)]])

    def background(self, bias):
        """High negative modes projected onto the two constant readers on each rail."""
        left, right, rates = self.spectators
        cost = np.hypot(rates, bias)
        a = np.sqrt((1+bias/cost)/2)
        b = -rates/(2*cost*a)
        v = np.vstack((left*a, right*b))
        return v @ v.conj().T

    def read(self):
        zero = np.zeros((2, 2), complex)
        return np.block([[self.read_a, zero], [zero, self.read_b]])


def resolve(ports, k, reverse=False):
    q = coupled(ports, k, reverse=reverse)
    s = constant(ports)
    u, values, vh = np.linalg.svd(q.toarray())
    v = vh.conj().T
    if values[-2]-values[-1] > 1e-11 or values[-3]-values[-2] < 1e-6:
        raise ValueError("Cannot isolate one pair of equal singular values")
    rate = values[-2:].mean()

    def align(frame):
        left, proj, right = np.linalg.svd(frame.conj().T @ s)
        if proj[1] < .01:
            raise ValueError("The lowest pair is dark at the resting reader")
        return frame @ (left @ right), proj

    a, first = align(v[:, -2:])
    b, second = align(u[:, -2:])
    transfer = b.conj().T @ (q @ a)
    np.testing.assert_allclose(q @ a, b @ transfer, atol=1e-12, rtol=0)
    np.testing.assert_allclose(q.conj().T @ b, a @ transfer.conj().T, atol=1e-12, rtol=0)
    high = (s.conj().T @ v[:, :-2], s.conj().T @ u[:, :-2], values[:-2])
    return Plane(rate, values[-3], np.array([first, second]), s.conj().T @ a,
                 s.conj().T @ b, transfer, high)
