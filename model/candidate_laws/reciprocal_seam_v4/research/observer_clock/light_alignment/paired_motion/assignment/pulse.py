"""Read all occupations after the booked pulses, with or without a common hold."""

from itertools import combinations

import numpy as np

from ..survey import dynamics


# Each entry lists the disjoint contacts and the pulse length in exchange intervals.
FOUR = ((((0, 3), (1, 2)), 1), (((0, 1), (2, 3)), 1))
THREE = ((((0, 2),), 1), (((1, 2),), 2), (((0, 1),), 1))
ONE = ((((0, 3),), 1), (((0, 1), (2, 3)), 2), (((1, 2),), 1))


def outcomes(protocol):
    return list(combinations(range(3 if protocol == THREE else 4), 1 if protocol == ONE else 2))


def generator(basis, links, parity, phase=0., blocked=0.):
    """In increasing position order. Phase is on the long side in that ordering."""
    h = np.zeros((len(basis), len(basis)), complex)
    for k, row in enumerate(basis):
        for a, b in links:
            if a in row and b in row:
                h[k, k] += blocked
            elif a in row or b in row:
                final = tuple(sorted(set(row) ^ {a, b}))
                sign = parity**sum(a < i < b for i in row)
                angle = phase*(1 if a in row else -1) if b-a > 1 else 0.
                h[basis.index(final), k] -= sign*np.exp(1j*angle)
                h[k, k] += 1
    np.testing.assert_allclose(h, h.T.conj(), rtol=0, atol=1e-14)
    return h


def evolve(protocol, parity, phase=0., blocked=0., hold=None, rate=1.):
    """Solve each full layer. A hold may supply one price vector per circuit."""
    basis = outcomes(protocol)
    if hold is None:
        hold = np.zeros((1, len(basis)))
    wave = np.zeros(hold.shape, complex)
    wave[:, 0] = 1.
    for links, length in protocol:
        h = generator(basis, links, parity, phase, blocked)
        h = h+np.eye(len(basis))*hold[:, None, :]/rate
        values, modes = np.linalg.eigh(h)
        coefficients = np.einsum("bij,bi->bj", modes.conj(), wave)
        coefficients *= np.exp(-1j*length*dynamics.RATE*values)
        wave = np.einsum("bij,bj->bi", modes, coefficients)
    rates = abs(wave)**2
    np.testing.assert_allclose(rates.sum(axis=1), 1., atol=1e-12, rtol=0)
    return rates


def contrast(protocol, rates):
    if protocol == ONE:
        return rates[..., 2]-rates[..., 1]
    if protocol == THREE:
        return rates[..., 1]-rates[..., 2]
    return rates @ np.array([0., 1., -1., -1., 1., 0.])


def compare():
    controls = {}
    for name, parity in (("coupled", -1), ("bypass", 1)):
        tri, four = [evolve(p, parity)[0] for p in (THREE, FOUR)]
        controls[name] = dict(three=tri.tolist(), four=four.tolist())
        for angle in (0., .41, 1.22, np.pi):
            one = contrast(ONE, evolve(ONE, parity, phase=angle))
            for blocked in (0., 2., -.37):
                counts = evolve(FOUR, parity, phase=angle, blocked=blocked)
                np.testing.assert_allclose(2*contrast(FOUR, counts), -parity*one, atol=1e-13)
        fake = evolve(THREE, parity, blocked=2.)
        np.testing.assert_allclose(fake[0], evolve(THREE, -parity)[0], atol=1e-13)
    return controls


def price(table, labels, protocol):
    """Square of the sum of two unit fields relative to two return currents."""
    centered = table-table.mean(axis=0)[None, :]-table.mean(axis=1)[:, None]+table.mean()
    i, j = np.array(outcomes(protocol)).T
    a, b = labels[:, i], labels[:, j]
    return centered[a, a]+centered[b, b]+2*centered[a, b]


def sample(data, rows, weight, table, protocol):
    """Two independent lowest-column draws. With the holds on, fix the charged arm."""
    starts = weight[rows[:, 0]]*weight[rows[:, 1]]
    total = starts.sum()
    if not 0 < total <= 1:
        raise ValueError("Invalid pair admission")
    weights = starts/total
    rate = dynamics.RATE*data.arrival**2
    result = {}
    for side in range(2):
        labels = data.terminals[rows, side]
        hold = price(table, labels, protocol)
        if hold.min() < 0 or hold.max() >= 2.4:
            raise ValueError("Check the two-charge reserve")
        scores = []
        for parity in (-1, 1):
            rates = evolve(protocol, parity, hold=hold, rate=rate)
            z = contrast(protocol, rates)
            scores.append(dict(mean=float(weights @ z), low=float(z.min()), high=float(z.max()),
                               counts=(weights @ rates).tolist()))
        result[side] = scores
    return dict(orders=len(rows), admitted=float(total), refusal=float(1-total), hold=result)
