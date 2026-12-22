"""Ideal three-write bin probabilities for a check of extension.complete.

There are no simulation records in this calculation. The withheld pulse
matrices are first imported in validate, after reconstruction.
"""
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm, qr

from ...executable_model.carrier import CELL_SEAMS
from .extension import complete

FACE = (5, 1, 0)  # home 0, in appointment order in HANKEL.md


def _native():
    """Only the three ordered rays. No list of the other positions."""
    def axes(g):
        return np.array([[g,0,1], [1,g,0], [0,1,g]]) / np.sqrt(1+g*g)

    h = np.zeros((3,5,5), complex)
    for k, (n,m) in enumerate(zip(axes((1+np.sqrt(5))/2), axes((1-np.sqrt(5))/2))):
        x,y,z = n
        cross = np.array([[0,-z,y], [z,0,-x], [-y,x,0]])
        h[k,:3,:3] = (np.eye(3)-np.outer(n,n)-1j*cross)/2
        u,v,w = m
        h[k,3:,3:] = -np.array([[1+w,u-1j*v], [u+1j*v,1-w]])/2
    return h


def _moments():
    harmonics = np.array([-2,-1,0,1,2])
    result = []
    for k in range(5):
        def integral(f):
            return quad(lambda x: f(x)*np.exp(-x*x/2), k, k+1,
                        epsabs=1e-14)[0]
        mass = integral(lambda x: 1)
        result.append([(integral(lambda x: np.cos(m*x)) +
                        1j*integral(lambda x: np.sin(m*x)))/mass for m in harmonics])
    return harmonics, np.array(result)


def _action(u):
    return np.kron(u, u.conj())


def _bins(h, moments):
    # Frequencies left minus right for the conjugation by exp(i x h).
    sectors = ((h @ h-h)/2, np.eye(5)-h @ h, (h @ h+h)/2)
    return np.array([sum(row[k-j+2]*np.kron(a, b.conj())
                         for k,a in enumerate(sectors) for j,b in enumerate(sectors))
                     for row in moments])


def identify(probabilities, harmonics, moments):
    """Use the sign probabilities alone to choose the minor and find its slopes."""
    value, slope = np.linalg.solve(moments.T, np.stack([np.ones(5), 1j*harmonics], 1)).T
    weights = np.kron(np.kron(value, value), value)
    base = np.tensordot(weights.real, probabilities, axes=1)
    rows = qr(base.T, mode='economic', pivoting=True)[2][:24]
    cols = qr(base[rows], mode='economic', pivoting=True)[2][:24]
    table = probabilities[:,rows][:,:,cols].reshape(5,5,5,24,24)

    def interpolate(slot):
        t = table
        for j in range(3):
            t = np.tensordot(slope if j == slot else value, t, axes=1)
        return t.real

    zero = interpolate(None)
    slopes = np.array([np.linalg.solve(zero.T, interpolate(j).T).T for j in range(3)])
    return slopes, rows, cols, zero


def setup():
    """Calculate ideal sign probabilities for every positive bin context."""
    harmonics, moments = _moments()
    a,b,c = [_bins(h, moments) for h in _native()]
    clock = _action(np.diag([1,1,1]+[np.exp(-1j*np.pi/6)]*2))
    channel = np.array([z @ y @ x @ clock for x,y,z in product(a,b,c)])
    plus = np.array([1,0,0,1,0]) / np.sqrt(2)
    rho = np.outer(plus,plus).ravel()
    left, right = rho @ channel, (channel @ rho).T
    table = (left @ channel @ right).real
    if table.min() < 0 or table.max() > 1:
        raise ValueError("invalid probabilities")
    slopes, rows, cols, zero = identify(table, harmonics, moments)
    return slopes, (left[rows], clock @ right[:,cols], zero)


def validate(answer, data):
    from ..chime import ports
    e, r, zero = data
    np.testing.assert_allclose(_native(), ports.H[list(FACE)], rtol=0, atol=1e-14)
    derivative, finite = [], []
    angle = .73
    for j,h in enumerate(ports.H):
        k = 1j*h
        tangent = np.kron(k, np.eye(5)) + np.kron(np.eye(5), k.conj())
        truth = (e @ tangent @ r).real
        derivative.append(float(np.max(abs(answer[j] @ zero - truth))))
        target = (e @ _action(ports.pulse(j,angle)) @ r).real
        finite.append(float(np.max(abs(expm(angle*answer[j]) @ zero - target))))
    other = sorted(set(range(12))-set(FACE))
    # An antipodal swap preserves the entire trace Gram and all three inputs.
    i,j = 4,7
    return dict(held_labels=other, angle=angle,
                max_derivative_error=max(derivative[k] for k in other),
                max_probability_error=max(finite[k] for k in other),
                control_labels=[i,j],
                swap_probability_change=float(np.max(np.abs(
                    (expm(angle*answer[i])-expm(angle*answer[j])) @ zero))))


def run():
    slopes, data = setup()
    answer, diagnostics = complete(slopes, FACE, CELL_SEAMS)
    gram = -np.einsum('ijk,lkj->il', answer, answer)/10
    return dict(input="Ideal conditional sign law, not sampled frequencies",
                order=list(FACE), bin_edges=list(range(6)),
                baseline_condition=float(np.linalg.cond(data[2])),
                rotations=diagnostics, gram_eigenvalues=np.linalg.eigvalsh(gram).tolist(),
                validation=validate(answer, data))


if __name__ == '__main__':
    report = json.dumps(run(), indent=2, allow_nan=False)
    Path(__file__).with_name('extension.json').write_text(report + '\n')
    print(report)
