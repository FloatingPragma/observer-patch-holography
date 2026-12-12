"""What angular labels survive the three local charge readings after transfer?"""

import argparse
from fractions import Fraction
import json
from math import log, sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import VACANT, swap_term
from . import weak_polarization as pol

SEED = 79044661258105
TRIALS = 2**55
PORTS = (0, 2, 8)
T = pol.c.p.T
I = np.eye(4)


def calibration():
    """Signed exchange against the restored vacancy on each of T's links."""
    c = pol.c
    final = np.rint(28*c.preset()).astype(int)
    final[:4] += 3*28
    if c.CUTS[3][1] != T or c.CUTS[5][0] != T:
        raise ValueError("Check orientation of the path and leaf")
    result = {}
    for j, value in zip(PORTS, (0, final[5], -final[3]), strict=True):
        e = Fraction(int(value), 28)
        changes = {}
        for stock in (0, 4, 5):
            out = swap_term(stock, VACANT, e)
            peer = swap_term(VACANT, stock, -e)
            back = swap_term(out.left, out.right, out.flux)
            if (out.flux != -peer.flux or (back.left, back.right, back.flux) != (stock, 0, e)):
                raise ArithmeticError("Wrong link or inverse")
            changes[stock] = [int(out.flux-e), int(peer.flux+e)]
        result[j] = dict(peer=c.ports.PEERS[T, j], initial=str(e), changes=changes)
    return result


def instruments(basis):
    """Compress the calibrated change flag and the earlier two-mouth symmetry."""
    ports = pol.c.ports
    words = ports.w.WORDS
    mirror, = (r for r in ports.fix((2, 8)) if np.any(r != np.arange(12)))
    order = [words.index(ports.move(x, mirror)) for x in words]
    even = (I+basis.T@basis[order])/2
    probes = {}
    for j, row in calibration().items():
        upper, first, second = np.array(words).T
        stocks = np.where(upper == j, 4, np.where((first == j) | (second == j), 5, 0))
        changed = [row["changes"][x] == [3, -3] for x in stocks]
        probes[j] = basis[changed].T@basis[changed]
    return (even, I-even), probes


def probabilities(pair, parity, m, gain):
    """Initial sign, signed change flag, then same, flipped, missed line or missed vacancy."""
    if gain not in (1, .5):
        raise ValueError("Expected full or half probe gain")
    # Forward and reverse exposures pi and 3 pi. The changed law gives two
    # complementary half exchanges. In both cases an unread round trip is exact.
    p = float(np.sin(np.pi*gain/2)**2)
    result = np.empty((2, 2, 4))
    for k, first in enumerate(parity):
        v = first@pair
        weight = np.linalg.norm(v)**2
        negative = np.vdot(v, m@v).real
        missed = p*(1-p)*negative
        for flag, op in enumerate((I-p*m, p*m)):
            branch = (weight-p*negative, p*negative)[flag]
            u = op@v
            same = np.linalg.norm(first@u)**2
            flip = np.linalg.norm(parity[1-k]@u)**2
            result[k, flag] = (same, flip, branch-missed-same-flip, missed)
    if result.min() < -1e-12 or abs(result.sum()-1) > 1e-12:
        raise ArithmeticError("Incomplete outcome law")
    return np.maximum(result, 0.)


def observe(matrix):
    basis, spin = pol.frame()
    parity, meters = instruments(basis)
    pair = matrix@pol.launch(spin)
    rate = float(np.linalg.norm(pair)**2)
    if not 0 < rate <= 1+1e-12:
        raise ValueError("No normalized arrival ensemble")
    pair /= sqrt(rate)
    rng = np.random.default_rng(SEED)
    rows = []
    for gain in (1, .5):
        for j in PORTS:
            p = probabilities(pair, parity, meters[j], gain)
            n = int(rng.binomial(TRIALS, min(1., rate)))
            if not n:
                raise ValueError("No arrivals")
            counts = rng.multinomial(n, p.ravel()/p.sum()).reshape(p.shape)
            q = counts[:, :, 1].sum()/n
            radius = sqrt(log(12/.01)/(2*n))
            rows.append(dict(port=j, gain=gain, arrivals=n, missed=TRIALS-n,
                             counts=counts.tolist(), flip=int(counts[:, :, 1].sum()),
                             prediction=float(p[:, :, 1].sum()),
                             interval=[max(0., q-radius), min(1., q+radius)]))
    return dict(seed=SEED, trials=TRIALS, links=calibration(), rate=rate, rows=rows)


def run(reverse=False):
    """Reuse the entire electrically active release and its common flag at exposure 38."""
    basis, _ = pol.frame()
    m, = pol.passage(pol.book(), basis, (38,), True, reverse, 16 if reverse else 15)
    return observe(m.T if reverse else m)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reverse", action="store_true")
    print(json.dumps(run(parser.parse_args().reverse), allow_nan=False, indent=2))
