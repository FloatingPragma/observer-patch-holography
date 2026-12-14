"""Preserve a charged visit while cancelling neutral turns with charge phases."""

import numpy as np
from scipy.linalg import expm

from ....dynamics import RATE


def contact(prices):
    return expm(-1j*(np.diag(prices)+RATE*np.array([[1., -1.], [-1., 1.]])))


def phases(u, visits):
    """Rows are before, between and after visits. Negative selects the inverse."""
    if visits not in (1, -3, 4, -4):
        raise ValueError("Unknown contact sequence")
    rows = np.ones((abs(visits)+1, 2), complex)
    if visits == 1:
        return rows
    a, b = u.diagonal()
    if abs(a) < 1e-12 or abs(u[1, 0]) < 1e-12:
        raise ValueError("Both charged orders must be accessible")
    row = np.array([-b/a, 1])
    reset = np.diag((u*row)@u).conj()
    if visits == -3:
        # A two-visit identity followed by an inverse charged visit.
        rows[1:] = row, reset*row, reset
    else:
        # Keep the first visit. The next three alone must give identity.
        if visits == -4:
            rows[0], rows[1] = row, reset
        if abs(a) < .5:
            raise ValueError("Transfer too strong for the two-visit splitter")
        rows[2, 0] = b/a*np.exp(2j*np.arccos(.5/abs(a)))
        pair = (u*rows[2])@u
        rows[3, 0] = -b*pair[1, 0]/(u[1, 0]*pair[0, 0])
        rows[4] = np.diag((u*rows[3])@pair).conj()
    if not np.all(abs(abs(rows)-1) <= 1e-12):
        raise ValueError("Nonunit charge phase")
    return rows/abs(rows)


def programme(prices, active, visits):
    """Pulse each active charged pair, pay all idle prices and pad to four counts."""
    rows = np.ones((abs(visits)+1, len(prices)), complex)
    rows[-1] = np.exp(1j*(abs(visits)-np.sign(visits))*prices)
    for j in active:
        pair = slice(j, j+2)
        rows[:, pair] = phases(contact(prices[pair]), visits)
    rows[-1] *= np.exp(1j*(4-abs(visits))*prices)
    return rows


def block(swaps, prices, active, visits, neutral=1.):
    """Execute the pulse sequence on the actual neutral representation."""
    size = len(swaps[0])
    rows = programme(prices, active, visits)
    h = np.kron(np.diag(prices), np.eye(size))
    for j in active:
        order = np.arange(8)
        order[j:j+2] = [j+1, j]
        gain = np.full(8, neutral)
        gain[j:j+2] = 1.
        h += RATE*np.repeat(gain, size)[:, None]*(np.eye(len(h))-np.kron(np.eye(8)[order], swaps[j]))
    turn = expm(-1j*h)
    z = np.repeat(rows, size, axis=1)
    result = np.diag(z[0])
    for pulse in z[1:]:
        result = pulse[:, None]*(turn@result)
    wait = np.exp(-1j*(4-abs(visits))*np.repeat(prices, size))
    return wait[:, None]*result


def releases(setup, layers, refocused, neutral=1.):
    """Use forward-time contacts for the flight and for the readout return."""
    _, swaps, prices, _, (_, _, _, ordinary) = setup
    steps = [[j-2 for j in group] for group in layers]
    forward, reverse = (4, -4) if refocused else (1, -3)
    a, b = [block(swaps, prices, links, forward, neutral) for links in steps]
    ra, rb = [block(swaps, prices, links, reverse, neutral) for links in steps]
    move, undo = b@a, ra@rb
    if not refocused:
        assert np.linalg.norm(move-ordinary) < 1e-11
    assert np.linalg.norm(undo@move-np.eye(len(move))) < 1e-11
    return move, undo
