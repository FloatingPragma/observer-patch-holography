"""Does a symmetric pair of weak impulses always cost nonnegative work?"""
import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from sympy import Matrix, Rational as Q, eye, trace

from ....electric import swap_term
from . import impulse, listeners

HERE = Path(__file__).resolve().parent
RIM = (1553752664, 1553752667, 1553752665, 1553752998, 1553752999, 1553752996)
# Swap A and B around the long way, restoring all intermediate stocks,
# then exchange across AB. The alternative uses the same word in reverse.
WORD = [1,2,3,4,5,4,3,2,1,0]


def opening(seed, word):
    stocks, flux = list(seed), [0]*6
    for i in word:
        j = (i+1)%6
        t = swap_term(stocks[i], stocks[j], flux[i])
        stocks[i], stocks[j], flux[i] = t.left, t.right, t.flux
    assert stocks == list(seed) and len(set(flux)) == 1
    return flux[0]


def check_rim(collider):
    get = listeners.native(listeners.ARCHIVE, collider.resolve()/"docs/LSS")
    listeners.geometry(get)
    i, s = listeners.A, 1
    for address, charge in zip(RIM, (-3,0,0,1,-3,1), strict=True):
        key, peers, _, reverse, row, electric = get(i)
        j, t = peers[s], reverse[s]
        assert (key,electric[6],row[4+s]>>4) == (address,charge,0)
        assert get(j)[1][t] == i and get(j)[3][t] == s
        assert ((row[7]>>s) & (get(j)[4][7]>>t) & 1) == 1
        i, s = j,(t+1)%3
    assert (i,s) == (listeners.A,1)


def lowest(f):
    """Price of the same two turns with an ideal lowest-line filter supplied."""
    d = np.array([j*(f+3)**2 + (6-j)*f**2 for j in range(3)])/36
    h = np.array([[1,-1,0],[-1,2,-1],[0,-1,1]])/2 + np.diag(d)
    energy, u = np.linalg.eigh(h)
    state = u[:,0]
    signs = []
    for n in (-1,1):
        psi = impulse.pulse(n) @ state
        # Direct odd counts on AB and BC plus measured diagonal work.
        signs.append(round(float(np.sum(abs(np.diff(psi))**2)/2
                                + d @ abs(psi)**2 - energy[0]),12))
    return dict(opening=f, acceptance=round(float(state[0]**2),12),
                energy=round(float(energy[0]),12),
                curvature=round(float(state[1]*(state[0]+state[2])),12), gains=signs)


def panel(f):
    # Retain the whole field energy of the ring. Its absolute opening cancels.
    diagonal = [Q(j*(f+3)**2 + (6-j)*f**2,36) for j in range(3)]
    h = Matrix([[1,-1,0],[-1,2,-1],[0,-1,1]])/2 + Matrix.diag(*diagonal)
    basis = [eye(3),h,h**2]
    gram = Matrix(3,3,lambda i,j: trace(basis[i]*basis[j]))
    coeff = gram.inv()*Matrix([v[0,0] for v in basis])
    rho = sum((x*b for x,b in zip(coeff,basis,strict=True)),Matrix.zeros(3))
    c = rho[0,1] + rho[1,2]
    # Match the positive and negative openings with identical waiting times.
    hf = np.array(h, dtype=float)
    waits, _ = impulse.stationary(np.array([[1,-1,0],[-1,2,-1],[0,-1,1]])/2
                                   + np.diag([0,.25,.50]))
    base = np.eye(3)
    parity = [(base[i]-base[i+1])/np.sqrt(2) for i in range(2)]
    def energy(state):
        return float(sum(abs(p @ state)**2 for p in parity)
                     + np.dot(np.array(diagonal,dtype=float),abs(state)**2))
    gains = []
    for n in [-1,1]:
        values = []
        for bits in product((0,1), repeat=3):
            v = expm(-1j*hf*(waits @ bits))[:,0]
            kicked = impulse.pulse(n) @ v
            np.testing.assert_allclose(abs(kicked),abs(v),atol=2e-14,rtol=0)
            values.append(energy(kicked)-energy(v))
        gains.append(round(sum(values)/8,12))
    np.testing.assert_allclose(gains, float(c)*(1-np.cos(np.pi/6)), atol=1e-12,rtol=0)
    return dict(opening=f, energy=list(map(str,diagonal)), curvature=str(c), gains=gains)


def run():
    impulse.inputs()
    for spectator in product(range(7),repeat=3):
        seed = (5,0,0,*spectator)
        assert opening(seed, WORD) == -3 and opening(seed, WORD[::-1]) == 3
        assert opening(seed, WORD+WORD[::-1]) == 0
    return dict(lead=79044661257994,manifest=listeners.MANIFEST,run=listeners.RUN,
                release=listeners.RELEASE, rim=RIM, edge_indices=WORD,
                panels=[panel(0),panel(-3)], filtered=[lowest(f) for f in (0,-3,3)],
                restEnergy=None)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    check_rim(args.collider)
    data = json.dumps(run(), indent=2)+"\n"
    if args.verify:
        assert (HERE/"circulation.json").read_text() == data
    else:
        print(data,end="")
