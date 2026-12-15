"""Direct spin-resolved occupation replay. No complementary columns or band fit."""

from functools import lru_cache

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..electric_source import source
from . import guide, motion


@lru_cache(maxsize=8)
def basis(size, net):
    """Integers encode the actual occupied seats of both kinds."""
    if size not in (2, 3, 4) or net not in (0, 1, 2):
        raise ValueError("Check the finite register size and charge sector")
    n = 2*size
    m = (1 << n)-1
    w = np.array([i for i in range(1 << (2*n))
                  if (i & m).bit_count()-(i >> n).bit_count() == net])
    ranks = np.full(1 << (2*n), -1)
    ranks[w] = np.arange(len(w))
    parity = np.array([(-1)**i.bit_count() for i in range(1 << (2*n))])
    return w, ranks, parity


def operator(f, size, net, *, hand=1, home=False, graded=True, flags=True, even=0., odd=0.,
             phase=1., enabled=True):
    """Couple actual blank words and pairs. Keep the electric cost of each tip."""
    w, index, parity = basis(size, net)
    n = 2*size
    diag = np.zeros(len(w))
    rows, cols, values = [], [], []

    def term(i, j, create, coefficient):
        a, b = 1 << i, 1 << j
        take = np.flatnonzero((w & (a+b)) == (0 if create else a))
        dest = index[w[take] ^ (a+b)]
        if min(dest) < 0:
            raise ValueError("The pair operation violated charge balance")
        # In a creation a† b† acts from right to left. At the two empty
        # seats the remaining interchange count is the intervening load.
        sign = parity[w[take] & (b-2*a)] if graded else np.ones(len(dest))
        rows.extend((take, dest))
        cols.extend((dest, take))
        values.extend((np.conj(coefficient)*sign, coefficient*sign))

    for direction, label, initial in ((0, 5, f), (n, -5, -f)):
        step = source.charge(label)
        d = ((initial-step)**2-initial**2)/PHASE_DENOMINATOR
        for site in range(size):
            i = direction+2*site
            a, b = (w >> i) & 1, (w >> (i+1)) & 1
            diag += RATE*(a ^ b)+d*b+(even+(-1 if direction else 1)*odd)*(a+b)
            if flags:
                diag += 2*RATE*a*b
            term(i, i+1, False, -RATE)
    strength = RATE*source.contact.CONVERT[0, source.contact.BASIS.index(5)] if enabled else 0.
    for site in range(size):
        for slot in range(1 if home else 2):
            term(2*site+slot, n+2*site+slot, True, strength)
            term(2*((site+hand) % size)+slot, n+2*site+slot, True, -phase*strength)
    rows.append(np.arange(len(w)))
    cols.append(np.arange(len(w)))
    values.append(diag)
    return coo_matrix((np.concatenate(values), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(len(w), len(w))).tocsr()


def launch(net, size, orbital):
    words, rank, _ = basis(size, net)
    y = np.zeros(len(words), complex)
    if net:
        y[rank[[1, 2]]] = orbital
    else:
        y[rank[0]] = 1
    return y


def detect(y, net, size, orbital):
    """Single port occupation including doubles, summed over all other holders."""
    words, rank, _ = basis(size, net)
    p = []
    for i in range(0, 4*size, 2):
        x = orbital if i < 2*size else orbital.conj()
        selected = (words >> i) & 3
        first = np.flatnonzero(selected == 1)
        second = rank[words[first] ^ (3 << i)]
        amplitude = x[0].conj()*y[first]+x[1].conj()*y[second]
        p.append(float(np.vdot(amplitude, amplitude).real+sum(abs(y[selected == 3])**2)))
    return p


def local(f, hand=1, stops=motion.LOCAL, size=guide.SIZE, **settings):
    orbital, _ = guide.prepare(f)
    records = []
    for net in (0, 1):
        h = operator(f, size, net, hand=hand, **settings)
        y = launch(net, size, orbital)
        start = np.vdot(y, h @ y)
        last = 0
        data = []
        for t in stops:
            y = expm_multiply((-1j*(t-last))*h, y)
            last = t
            if abs(np.linalg.norm(y)-1)+abs(np.vdot(y, h @ y)-start) > 1e-9:
                raise ValueError("Failed the complete work or occupation check")
            data.append(detect(y, net, size, orbital))
        records.append(data)
    return np.array(records).transpose(1, 0, 2)
