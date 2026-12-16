"""Lower cost of a charge supported wholly outside its placement minima."""

from math import exp, factorial

import numpy as np

from ..blank import spectrum
from ..joined import threshold
from ..joint_price import bath
from ..return_field import comparison


SCALAR = .147
SOFT = .0538
HARD = .091
COUNT = 3
EXCITED = .222
FULL = .192
FRACTION = .25
SHARE = .17
OFFSET = .2085
COUPLING = .16754


def outgoing(data, n, theta, alpha, cut, count):
    """Bound the creation term and compute the exact vacuum to excited Gram."""
    i, j, e, f, sign = spectrum.stars(n, data.edges)
    a = data.edges[:, 0]

    def product(weight):
        z = np.empty(len(e))
        for start in range(0, len(e), 512):
            sl = slice(start, start+512)
            z[sl] = np.einsum("ij,ij->i", alpha[e[sl]], alpha[f[sl]]*weight)
        return sign*z

    def turn(start, edge):
        direct = (a[edge] == start)[:, None, None]
        return np.where(direct, data.turns[edge], threshold.adjoint(data.turns[edge]))

    if not 0 < cut < min(theta):
        raise ValueError("Check shifted occupation price")
    size = np.einsum("ij,ij->i", alpha, alpha)
    vacuum = np.exp(-size/2)
    first = 1/(theta-cut)
    first[:count] *= 2
    z = product(1.)
    order = spectrum.ORDER
    series = sum((m+1)*z**(m-1)/(m*factorial(m)) for m in range(2, order+1))
    value = product(first)+product(1/(theta-cut/2))*series
    cross = threshold.adjoint(turn(i, e)) @ turn(j, f)

    def gram(kernel):
        coeff = bath.G**2*vacuum[e]*vacuum[f]*kernel
        mat = threshold.blocks(i, j, coeff[:, None, None]*cross, n)
        return (mat+mat.conj().T)*.5

    # For m >= order+1 the ratio (m+1)/(m min(theta)-cut) decreases.
    m = order+1
    r = float(max(size))
    tail = 9*bath.G**2*exp(r)*r**m*(m+1)/(factorial(m)*(m*min(theta)-cut))
    return gram(value), float(tail), gram(np.expm1(z))


def correction(data, theta, alpha, count, delta, gap):
    """Bounds on the slow diagonal correction and the displaced scalar term."""
    if not (0 < count < len(theta) and min(theta) >= gap and
            delta < min(2*gap, min(theta[count:]))):
        raise ValueError("Need the slow subspace and a positive complement margin")
    size = np.einsum("ij,ij->i", alpha, alpha)
    slow = np.einsum("ij,ij->i", alpha[:, :count], alpha[:, :count])
    fast = alpha[:, count:]
    mass = np.einsum("ij,ij->i", fast, fast*(1/(theta[count:]-delta)))
    mass += (np.expm1(size)-size)/(2*gap-delta)

    def at_ends(w):
        return np.bincount(data.edges.ravel(), weights=np.repeat(w, 2))

    diagonal = at_ends(bath.G*np.exp(-size/2)*slow)
    scalar = at_ends(3*bath.G**2*slow*np.exp(-size)*mass)
    return diagonal, scalar


def reduced(data, n, theta, alpha, static, block, scalar, target, soft, count, share):
    """Return a spin comparison repeated for each of the slow modes."""
    delta = target-scalar
    diagonal, scalar_cost = correction(data, theta, alpha, count, delta, soft)
    loss, tail, cross = outgoing(data, n, theta, alpha, delta-soft, count)
    prices = static+soft-diagonal-(1+1/share)*scalar_cost
    matrix = block+comparison.diagonal(prices)-(1+share)*loss
    return matrix, (1+share)*tail, cross


def certify(data, n, theta, alpha, floor):
    """First check the excited floor, then reuse it in the vacuum comparison."""
    if not (theta[COUNT] >= HARD and min(theta) >= SOFT and np.all(np.diff(theta) >= 0)
            and max(floor) < .647 and 3*bath.G*8e-9/data.smallest <= comparison.ANGLE):
        raise ValueError("Check chart and frequency registration")
    cut = (FULL-FRACTION*EXCITED)/(1-FRACTION)-SCALAR
    block, penalty, tail = threshold.reduced(theta, alpha, data.edges, data.turns, n, [], cut)
    matrix, excited_tail, cross = reduced(data, n, theta, alpha, floor, block, SCALAR,
                                          EXCITED, SOFT, COUNT, SHARE)
    err = comparison.square(matrix, EXCITED, excited_tail)
    combined = block+comparison.diagonal(floor)-penalty/(1-FRACTION)
    check = comparison.square(combined, FULL, tail/(1-FRACTION))
    angle = comparison.ANGLE
    allowance = angle*(1+2*COUPLING**.5+angle)
    offset = comparison.square(block+comparison.diagonal(floor)-cross, OFFSET+allowance)
    return dict(soft=theta[:COUNT].tolist(), next=float(theta[COUNT]),
                offset=OFFSET, offset_error=offset, allowance=allowance,
                excited=EXCITED-comparison.ANGLE, excited_error=err, excited_tail=excited_tail,
                price=FULL-comparison.ANGLE, error=check, tail=tail/(1-FRACTION), cut=cut)
