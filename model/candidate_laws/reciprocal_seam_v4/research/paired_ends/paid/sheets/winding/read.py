"""Infer a spatial attenuation length and a charged energy from counter records."""

from math import asin, log, sin, sqrt

import numpy as np

from ...read import Unresolved, intersects
from .. import Q, T, reader, store
from . import ANGLES, PHASES, SPAN, STEP, TRIALS

BUDGET = log(2*65536/.01)
# Log pointer, deeper roots, discrete dial alias and arithmetic.
SYSTEMATIC = 3e-8
LINK = 2e-7


def decode(rows):
    a = np.asarray(rows)
    if a.shape != (ANGLES, 5) or a.dtype.kind not in "iu":
        raise ValueError("Malformed angular count table")
    if np.any(a < 0) or np.any(a > TRIALS) or np.any(a[:, :3].sum(axis=1) != TRIALS):
        raise ValueError("Inconsistent attempts")
    selected = TRIALS-a[:, 0].astype(np.int64)
    if np.min(selected) <= 0:
        raise Unresolved("No signed events")
    eps = sqrt(BUDGET/(2*TRIALS))
    if np.max(abs(selected/TRIALS-.5)) > eps:
        raise Unresolved("Sign balance fails")
    cost = a[:, 3:]/TRIALS
    if np.max(abs(cost[:, 0]-cost[:, 1])) > 2*eps:
        raise Unresolved("Unbalanced neutral branch")
    return SPAN*(2*a[:, 2]/selected-1), int(min(selected))


def harmonic(table, order):
    """Complex discrete coefficient and absolute error, excluding the constant."""
    values, n = table
    coeff = np.mean(values*np.exp(-1j*order*np.array(PHASES)))
    # Orthogonal sine and cosine weights each have squared sum ANGLES/2.
    error = SPAN*sqrt(2*BUDGET/(ANGLES*n))+SYSTEMATIC
    return coeff, error


def positive(coeff, error):
    if abs(coeff.imag) > error or coeff.real >= -error:
        raise Unresolved("No negative real winding")
    return np.array([-coeff.real-error, -coeff.real+error])


def registration(table):
    a = positive(*harmonic(table, 1))
    b = positive(*harmonic(table, 2))
    per_layer = 16*a**2/b[::-1]
    branches = [(d, g) for d in range(116, 137, 2) for g in range(1, 65)
                if per_layer[0]*d <= g <= per_layer[1]*d]
    if len(branches) != 1:
        raise Unresolved("No unique period and multiplicity")
    return branches[0]


def attenuation(magnitude, d, order=1):
    if magnitude[0] <= 0 or magnitude[1]*16*d*order >= 1:
        raise Unresolved("No resolved spatial falloff")
    return -np.log(16*d*order*magnitude[::-1])/(order*d)


def squared(decay):
    return (T*np.sinh(decay))**2+np.array([-LINK, LINK])


def fit(tables):
    d, multiplicity = registration(tables[1])
    if multiplicity != 2:
        raise Unresolved("Charge does not have a resolved doublet")
    intervals = []
    for table in tables:
        rates = [attenuation(positive(*harmonic(table, n)), d, n) for n in (1, 2)]
        intervals.append(np.array(reader.join(*rates)))
    neg, centre, pos = [squared(k) for k in intervals]
    curvature = 2*centre-neg[::-1]-pos[::-1]
    if curvature[0] <= 0 or centre[0] <= 0:
        raise Unresolved("No finite positive calibration")
    v2 = 2*STEP**2/curvature[::-1]
    shift = pos-neg[::-1]
    corners = np.outer(shift, v2)/(4*STEP)
    fee = np.array([corners.min(), corners.max()])
    minimum = max(0., fee[0], -fee[1])
    mass = np.sqrt(v2*centre+np.array([minimum, max(abs(fee))])**2)
    return dict(period=d, multiplicity=multiplicity, speed=np.sqrt(v2), fee=fee,
                rest=mass, rates=intervals, compton=T*np.sqrt(v2)/mass[::-1])


def magnitude(k, distance):
    return np.exp(-k[::-1]*distance)/(16*distance)


def remote(tables, result):
    re, n = [], []
    for values, total in tables:
        re.append(values)
        n.append(total)
    # Opposite phases recover the real and imaginary parts separately.
    z = (re[0]-re[1]+1j*(re[2]-re[3]))/2
    d, k = result["period"], result["rates"][1]

    def distance(order):
        coeff, eps = harmonic((z, min(n)), order)
        return positive(coeff, 2*eps)

    near = distance(2)
    allowed = [h for h in range(2, d-1) if intersects(magnitude(k, 2*d-h), near)]
    if len(allowed) != 1:
        raise Unresolved("No unique sheet separation")
    h = allowed[0]
    return h, bool(intersects(magnitude(k, 2*d+h), distance(-2)))


def surface(table, result):
    coeff, error = harmonic(table, 1)
    if abs(coeff) <= error:
        raise Unresolved("Missing surface fringe")
    angle, pad = np.angle(-coeff), asin(error/abs(coeff))
    shift = reader.one((angle-pad)/Q, (angle+pad)/Q, range(-64, 65))
    k = attenuation(abs(coeff)+np.array([-error, error]), result["period"])
    change = squared(k)-squared(result["rates"][1])[::-1]
    reference = (T*sin(Q))**2
    return shift, change/reference, bool(change[0] <= reference <= change[1])


def infer(records):
    fit_data = [decode(t) for t in records["fit"]]
    solution = fit(fit_data)
    d = solution["period"]
    third = [bool(intersects(magnitude(k, 3*d), positive(*harmonic(t, 3))))
             for t, k in zip(fit_data, solution["rates"], strict=True)]
    # At w = STEP/2 the interpolation weights for -STEP, 0, STEP
    # are -1/8, 3/4 and 3/8 respectively.
    neg, centre, pos = [squared(k) for k in solution["rates"]]
    expected = (-neg[::-1]+6*centre+3*pos)/8
    test = harmonic(decode(records["check"]), 1)
    observed = squared(attenuation(positive(*test), d))
    h, farther = remote([decode(row) for row in records["across"]], solution)
    axes = [surface(decode(row), solution) for row in records["surface"]]
    solution.update(shift=[s for s, _, _ in axes], separation=h,
                    third=third, reserve=bool(intersects(expected, observed)),
                    farther=farther, ratio2=[r for _, r, _ in axes],
                    isotropic=[passed for _, _, passed in axes])
    return solution


def check(records, result, side):
    if side not in (1, -1):
        raise ValueError("Unknown debit sign")
    colour = reader.geometry(records["colour"])
    direct = store.debit(reader.mean(records["direct"], (2,)))
    fee = result["fee"] if side == 1 else -result["fee"][::-1]
    return dict(geometry=all(colour[k] == result[k] for k in ("period", "shift", "separation")),
                speed=bool(intersects(result["speed"], colour["speed"])),
                debit=bool(intersects(result["rest"]+fee, direct)), direct=direct)
