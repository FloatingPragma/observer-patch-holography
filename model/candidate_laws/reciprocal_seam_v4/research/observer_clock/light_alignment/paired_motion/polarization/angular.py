"""Apply scalar link exposures to the occupied modes, then compare their order."""

from itertools import combinations
from math import ceil, pi

import numpy as np
from scipy.linalg import expm

from . import motion, supply
from .transport import AXES, I


def exterior(u, count):
    """Occupation transfer in lexicographic slot order."""
    choices = list(combinations(range(len(u)), count))
    return np.array([[np.linalg.det(u[np.ix_(i, j)]) for j in choices] for i in choices])


def links(ports, coherent=True):
    """Combine the actual oriented transfers. Reflections do not participate."""
    n = len(ports.reports)
    counts = np.sum(ports.targets[:n] < n, axis=0)
    if not np.all(counts == counts[::-1]):
        raise ValueError("Check orientation partners")
    r = ports.directions
    weights = ports.weights*counts/n
    gram = r.T @ (weights[:, None]*r)
    command = r @ np.linalg.inv(gram)
    command /= np.max(np.linalg.norm(command, axis=1))
    p = (I+coherent*np.einsum("ia,abc->ibc", r, AXES))/2
    contact = weights[:, None, None]*p
    return contact.sum(axis=0), -1j*np.einsum("ia,ijk->ajk", command, contact)


def transfer(q):
    """Finish an exact resonant transfer with exposure no larger than unity."""
    rate = np.linalg.norm(q)/np.sqrt(2)
    if rate < 1e-10:
        raise ValueError("No direction transfer")
    turns = ceil(pi/(2*rate))
    exposure = pi/(2*rate*turns)
    h = np.zeros((4, 4), complex)
    h[2:, :2] = q
    h[:2, 2:] = q.conj().T
    return expm(-1j*turns*exposure*h), turns, exposure


def turn(reference, directions, axis, filled=3):
    """One vector pulse followed by one scalar pulse. Preserve both charge sectors."""
    v = np.asarray(axis)
    q = np.einsum("i,ijk->jk", v/np.linalg.norm(v), directions)
    first, ticks, level = transfer(q)
    second, stop, strength = transfer(reference)
    u = exterior(second, filled) @ exterior(first, filled)
    # A0 A1 B0, A0 A1 B1 or A0, A1 for a positive vacancy.
    if filled not in (1, 3) or np.linalg.norm(u[2:, :2]) > 1e-11:
        raise ValueError("Unreturned supply or wrong occupancy")
    return u[:2, :2], dict(counts=[ticks, stop], levels=[level, strength])


def filters(turn):
    """Difference against a phase reference. Probabilities include refusal."""
    return [(I+t*1j*turn)/2 for t in (1, -1)]


def crossing(first, second, gate):
    """Interchange two entire two-mode banks. Keep failed selections."""
    embed = np.eye(16)[:, [10, 9, 6, 5]]  # 1010, 1001, 0110, 0101
    inputs = embed @ np.kron(first, second)/2
    crossed = inputs
    for k in (1, 0, 2, 1):
        switch = np.kron(np.kron(np.eye(2**k), gate), np.eye(2**(2-k)))
        crossed = switch @ crossed
    return np.array([np.linalg.norm((inputs-crossed)/2)**2,
                     np.linalg.norm((inputs+crossed)/2)**2, 1-np.linalg.norm(inputs)**2])


def experiment(ports, rng):
    ref, vec = links(ports)
    turns = [turn(ref, vec, e) for e in np.eye(3)]
    u = [x for x, _ in turns]
    reverse = [turn(ref, vec, e, 1)[0] for e in np.eye(3)]
    axes = ports.directions/np.linalg.norm(ports.directions, axis=1)[:, None]
    chosen = [filters(turn(ref, vec, axis)[0])[0] for axis in axes]
    # Read a scalar return against a controlled sequence with the same duration.
    def difference(x, y):
        return float(np.linalg.norm((x-y)/2)**2/2)
    orders = [difference(a @ b, b @ a) for a, b in combinations(u, 2)]
    turns2 = [[difference(x @ x, I), difference(np.linalg.matrix_power(x, 4), I)]
              for x in u+reverse]
    transfers = np.array([[np.linalg.norm(b @ a)**2/2 for b in chosen] for a in chosen])
    expected = (1+axes @ axes.T)/4
    np.testing.assert_allclose(transfers, expected, rtol=0, atol=1e-12)
    # The crossing sign comes from actual crossed and retraced paths on the fork.
    gate = supply.wires.interchange(supply.wires.turns.sparse())
    sign = float(gate[-1, -1])
    phase = filters(u[2])
    exchange = [crossing(phase[0], b, gate) for b in phase]
    bypass = crossing(phase[0], phase[0], np.eye(4)[[0, 2, 1, 3]])
    rates = np.clip(np.array(exchange), 0., 1.)
    return dict(pulses=[p for _, p in turns], order=orders, full=turns2,
                filter_error=np.max(abs(transfers-expected)), sign=sign,
                selection=rates, counts=[rng.multinomial(motion.COPIES, row) for row in rates],
                bypass=bypass, inactive=float(np.linalg.norm(links(ports, False)[1])),
                axis_matrix=np.stack((np.real(u), np.imag(u)), axis=-1))
