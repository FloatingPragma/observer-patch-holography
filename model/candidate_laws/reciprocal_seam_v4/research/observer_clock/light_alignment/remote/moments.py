"""Tighter errors for the position statistics on a stationary charged line."""

from math import sqrt

import numpy as np
from scipy.sparse.linalg import LinearOperator, cg

from ..carrier_test.flight import Contact


def parity(line, selected):
    """Use a signed position product as a second test vector for the residual."""
    y = line.state
    bits = line.booking.positions
    if not selected or len(set(selected)) != len(selected):
        raise ValueError("Choose a nonempty subset of positions")
    sign = np.prod(1-2*bits[:, selected], axis=1)
    mean = float(sign @ (y*y).sum(axis=1))
    lack = sum(y-y[line.booking.flips[k]] for k in selected)/len(selected)
    r = sqrt(sum(line.residual))
    eta, shift = line.angle, line.loss
    # The discarded modes and the ceiling are orthogonal to the signed trial.
    overlap = ((shift+sqrt(line.residual[0])+eta*r)/(2*line.g*len(selected))
               + eta*np.linalg.norm(lack))
    error = 2*eta**2+2*overlap
    return np.array([mean, error])


def response(line, contact, selected):
    """Test the residual against the response to this particular position question."""
    mean, coarse = parity(line, selected)
    sign = np.prod(1-2*line.booking.positions[:, selected], axis=1)
    bound, defect = dual(line, contact, line.state*sign[:, None], mean)
    return mean, min(coarse, bound), coarse, defect


def dual(line, contact, operated, mean):
    """Error for a Hermitian contraction from its centred action on the trial."""
    psi = line.state.ravel()
    target = operated.ravel()-mean*psi

    def apply(x):
        return contact.matrix @ x-line.energy*x+psi*(psi @ x)

    shifted = LinearOperator(contact.matrix.shape, matvec=apply, dtype=float)
    column, info = cg(shifted, target, rtol=1e-10, atol=1e-12, maxiter=256)
    if info != 0:
        raise ValueError("Unresolved charge response")
    column -= (column @ psi)*psi
    internal = contact.matrix @ column-line.energy*column-target
    exterior = contact.leak(column.reshape(line.state.shape))
    defect = np.hypot(np.linalg.norm(internal), exterior)
    eta = line.angle
    off = (eta*defect+np.linalg.norm(column)*(eta*line.loss+sqrt(line.residual[0])))
    tight = 2*off+(1+abs(mean))*eta**2
    return tight, defect


def frequencies(line):
    if len(line.state) != 4:
        raise ValueError("Two active contacts required")
    contact = Contact(line)
    x, y, z = (response(line, contact, subset) for subset in ([0], [1], [0, 1]))
    a, b, joint = x[0], y[0], z[0]
    value = (joint-a*b)/4
    error = (z[1]+abs(b)*x[1]+abs(a)*y[1]+x[1]*y[1])/4
    flipped = sum(line.state[row] for row in line.booking.flips)/2
    mean = float(np.sum(flipped*line.state))
    width, _ = dual(line, contact, flipped, mean)
    return dict(means=[a, b, joint], widths=[x[1], y[1], z[1]],
                exchange=(2*line.g*(1-mean+np.array([-width, width]))).tolist(),
                coarse=[x[2], y[2], z[2]], defects=[x[3], y[3], z[3]],
                connected=[value-error, value+error])


def connected(means, precision):
    """Covariance from three pairs of sign frequencies, with simultaneous error bars."""
    x, y, z = means
    value = (z-x*y)/4
    error = precision*(1+abs(x)+abs(y)+precision)/4
    return [value-error, value+error]
