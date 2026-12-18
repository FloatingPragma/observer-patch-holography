"""One charged marker crosses the neutral on the registered fork 204 line."""

from functools import lru_cache

import numpy as np
from scipy.linalg import expm

from ...common.settled.sky import sky
from ...common.settled.skyflight import shared
from ..charge import release as law
from ..dimer.exchange import release
from ..dimer.exchange.echo import echo

D, B, A, C, H, J = range(6)
PHASES = echo.phases(5)
SOURCES = ((D, 5), (D, 1), (J, 5), (J, 1))


@lru_cache(maxsize=4)
def bias(word):
    # The search of all six ports in the same registered polar experiment.
    p = shared.joint(word).sum(axis=1)
    return float(np.round(p[0]-p[1], 12))


@lru_cache(maxsize=3)
def poles(axis):
    return np.stack([sky.prepare(axis, sign)[A:C+1] for sign in (1, -1)])


@lru_cache(maxsize=8)
def prepare(sender, mark, shifted):
    if (sender, mark) not in SOURCES:
        raise ValueError("Unregistered carrier")
    links = sky.registration()["edges"]
    order = sorted(range(5), key=lambda k: links[k][0])
    edges = [(i, i+1) for i in order]
    stock = {i: 0 for i in range(6)}
    stock[A], stock[sender] = 4, mark
    fields = [f for _, f in links]
    if shifted:
        fields[A] += (1 if sender == D else -1)*(1 if mark == 5 else -3)
    s = law.Sector(edges, stock, [fields[i] for i in order])
    assert len(s.words) == 30
    assert tuple(tuple(s.edges[e][0] for e in layer) for layer in s.layers) == ((C, B), (H, D, A))
    return s


def reports(sender, mark):
    """The two sharp AC link reports at each setting, oriented towards the mirror."""
    result = []
    for shifted in (False, True):
        s = prepare(sender, mark, shifted)
        edge = s.edges.index((A, C))
        pair = []
        for seat in (A, C):
            values = {int(f[edge]) for w, f in zip(s.words, s.fluxes, strict=True) if w[seat] == mark}
            assert len(values) == 1
            pair.append(values.pop())
        result.append(pair if sender == D else [-v for v in pair[::-1]])
    return result


@lru_cache(maxsize=96)
def questions(sender, mark, shifted, rate=1., *, copied=False, generator=False):
    """The 22 charge-only effects on the two neutral launch amplitudes."""
    s = prepare(sender, mark, shifted)
    if generator or rate != 1.:
        # The changed law multiplies the whole release, prices and exchange together.
        gates = [expm(-1j*rate*s._generator(g)) for g in s.layers]
    else:
        gates = [u.toarray() for u in release.gates(s)]
    charge = np.array([w.index(mark) for w in s.words])
    neutral = np.array([w.index(4) for w in s.words])
    start = [np.flatnonzero((charge == sender) & (neutral == i))[0] for i in (A, C)]
    states = np.broadcast_to(np.eye(len(s.words))[:, start], (22, len(s.words), 2)).astype(complex)
    if copied:
        rho = np.einsum("in,jm->nmij", states[0], states[0].conj())
    for count in range(1, 13):
        u = gates[(count-1) % 2]
        if copied:
            rho = u @ rho @ u.conj().T
            rho *= charge[:, None] == charge[None, :]
            continue
        states = u @ states
        if count % 2 == 0:
            if count < 12:
                states[:, charge == sender] *= np.tile(PHASES, 2)[:, None, None]
            states[11:, charge == J-sender] *= -1
    if copied:
        final = np.diagonal(rho, axis1=-2, axis2=-1)[..., charge == sender].sum(axis=-1)
        result = np.broadcast_to(final.T, (22, 2, 2))
    else:
        final = states[:, charge == sender]
        result = final.conj().transpose(0, 2, 1) @ final
    return result.reshape(2, 11, 2, 2)


def probabilities(operators, axis):
    p = poles(axis)
    result = np.einsum("ki,abij,kj->kab", p.conj(), operators, p)
    assert np.max(abs(result.imag)) < 1e-12
    return result.real
