"""What reaches the charge probes when a third contact opens at each end?"""

import argparse
import json
from math import log, sqrt

import numpy as np
from scipy.special import jv, betaincinv

from . import weak_corridor as c

SEED = 79044661258072
EXTRA = ((2, 35), (12, 36))
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
AXES = np.array([[-1., 0, -3], [5., -2, -1]])
WAITS = tuple(range(20, 73, 2))
ATTEMPTS = 2**51


def frame():
    """Real quaternion frame from the sharp input and two charge probes."""
    basis = c.t.delivery.f.star.basis()
    v = basis[c.w.WORDS.index(c.p.g.TRIPLE)].copy()
    v /= np.linalg.norm(v)
    x, y = c.t.currents(c.t.R)[:2]
    strength = np.linalg.norm(x)/2
    x, y = x/strength, y/strength
    q = np.column_stack((v, x@v, y@v, x@y@v))
    if not np.allclose(q.T@q, np.eye(4), atol=1e-12, rtol=0):
        raise ArithmeticError("Charge axes lost orthogonality")
    return basis@q, 1j*q.T@np.stack([x, y, x@y])@q


def book():
    """Add two vacant slots on the verified leaves outside the three faces."""
    words, index = c.space(c.N+2)
    rep, orbit, pop = c.sectors(words, index, False)
    h = c.exchange(words, index, rep, orbit, pop, c.EDGES+EXTRA)
    shift = c.shift(words, third=True)
    offsets = np.r_[c.preset(), 0., 0.]
    e = (shift*(shift+2*offsets)).sum(axis=1)/36
    return c.Release(words, index, orbit, pop, e, h)


def transfer(h, source, target, waits, radius=15):
    """Project each Chebyshev term before summing. The centre is 12."""
    z = radius*np.asarray(waits)
    k = np.arange(int(1.5*max(z))+96)
    coeff = 2*(-1j)**(k[:, None] % 4)*jv(k[:, None], z)
    coeff[0] /= 2
    out = np.zeros((len(z), source.shape[1], source.shape[1]), complex)
    a, b = source, h@source
    for row in coeff:
        out += row[:, None, None]*target(a)
        a, b = b, 2*(h@b)-a
    return out


def passage(b, basis, waits, priced, reverse=False, radius=15):
    if b.energy.min() < -3 or b.energy.max() > 3 or radius < 15:
        raise ArithmeticError("Check spectral enclosure")
    h = b.kinetic.copy()
    h.setdiag(h.diagonal()+priced*b.energy-12)
    h.data /= radius
    source = np.zeros((len(b.words), 4))
    source[b.positions(int(reverse))] = basis[:, None, :]/sqrt(12)
    goal = b.positions(int(not reverse))

    def target(a):
        return basis.T@a[goal].sum(axis=1)/sqrt(12)

    return transfer(h, source, target, waits, radius)


def launch(spin):
    x, _, z = spin
    up = (np.eye(4)+z)[:, 0]/sqrt(2)
    return np.column_stack([up, x@up])/sqrt(2)


def effects(pair, spin, mark):
    """Joint probabilities for every setting after the common arrival flag."""
    for axis in AXES:
        obs = (axis/np.linalg.norm(axis))@PAULI.reshape(3, 4)
        for t in spin[1:]:
            probs = []
            for a in (1, -1):
                proj = (np.eye(2)+a*obs.reshape(2, 2))/2
                if mark:
                    proj = np.diag(np.diag(proj))
                for b in (1, -1):
                    op = pair.conj().T@((np.eye(4)+b*t)/2)@pair
                    probs.append(float(np.sum(op*proj).real))
            if min(probs) < -1e-13 or abs(sum(probs)-1) > 1e-12:
                raise ArithmeticError("Incomplete spin measurement")
            yield np.maximum(probs, 0.)


def observe(rng, matrix, spin, mark=False):
    """Aggregate iid detector counts, including every failed passage."""
    pair = matrix@launch(spin)
    chance = float(np.linalg.norm(pair)**2)
    probs = np.array(list(effects(pair/sqrt(chance), spin, mark)))
    sign = np.array([1, 1, 1, -1])
    product = np.array([1, -1, -1, 1])
    total = int(rng.binomial(ATTEMPTS, chance))
    counts = rng.multinomial(total, probs.ravel()/4).reshape(4, 4)
    if not total:
        raise ArithmeticError("No complete arrivals")
    score = float(4*sign@counts@product/total)
    tail = .01/8192
    rad = 8*sqrt(log(1/tail)/(2*total))
    return dict(probability=chance, arrivals=total, missed=ATTEMPTS-total,
                rate=[float(betaincinv(total, ATTEMPTS-total+1, tail)),
                      float(betaincinv(total+1, ATTEMPTS-total, 1-tail))],
                counts=counts.tolist(), predicted=float(sign@probs@product),
                chsh=[score-rad, score+rad])


def run(priced=True, scan=False, reverse=False):
    basis, spin = frame()
    waits = WAITS if scan else (38, 64)
    matrices = passage(book(), basis, waits, priced, reverse, 16 if reverse else 15)
    if reverse:
        matrices = matrices.transpose(0, 2, 1)
    rng = np.random.default_rng(SEED+int(not priced))
    rows = []
    for wait, matrix in zip(waits, matrices, strict=True):
        if wait in (38, 64):
            samples = [observe(rng, matrix, spin, m) for m in (False, True)]
        else:
            samples = []
        rows.append(dict(wait=wait, real=matrix.real.tolist(), imag=matrix.imag.tolist(),
                         samples=samples))
    return dict(priced=priced, attempts=ATTEMPTS, records=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--park", action="store_true")
    parser.add_argument("--scan", action="store_true")
    parser.add_argument("--reverse", action="store_true")
    args = parser.parse_args()
    print(json.dumps(run(not args.park, args.scan, args.reverse), allow_nan=False, indent=2))
