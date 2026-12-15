"""Spatial readout from a charge moving between bearings. No chart lift acts on it."""

from math import sqrt

import numpy as np

from ...charts import booked_generators
from ..electric_source.source import charge


def bearings():
    p = booked_generators()[:, :3, :3]
    return 2*p[:, [2, 0, 1], [1, 2, 0]].imag


def links(q, phases=None):
    """Use one normalized weak overlap per third of electric charge."""
    if type(q) is not int:
        raise ValueError("Charge must be integral in thirds")
    n = bearings()
    edges = (n @ n.T > 0) & ~np.eye(len(n), dtype=bool)
    v = np.linalg.eigh(-booked_generators()[:, 3:, 3:])[1][:, :, -1]
    if phases is not None:
        v = phases[:, None]*v
    z = (v.conj() @ v.T)[edges]
    result = np.zeros(edges.shape, complex)
    result[edges] = (z/abs(z))**(-q)
    return result


def selection(a):
    """The two zeros reject the other port channels. Apply on both seats together."""
    b, c = -sqrt((5+sqrt(5))/2), sqrt(5-2*sqrt(5))
    d = sqrt((25+5*sqrt(5))/2)
    eye = np.eye(len(a))
    return (a-b*eye) @ (a-c*eye)/((d-b)*(d-c))


def prepare(side):
    q = charge(-5 if side else 5)
    a = links(q)
    p = selection(a)
    if np.linalg.norm(p @ p-p) > 1e-10:
        raise ValueError("The fixed filter requires the charged contact")
    return a, p


def orders(projector, start, axes):
    """Coherently compare two orders with all failures in the third bin."""
    w = projector[:, start]/np.linalg.norm(projector[:, start])
    actions = [projector @ (x[:, None]*projector) for x in axes @ bearings().T]
    paths = np.array([[x @ (y @ w) for y in actions] for x in actions])
    other = paths.transpose(1, 0, 2)
    plus = np.linalg.norm(paths+other, axis=2)**2/4
    minus = np.linalg.norm(paths-other, axis=2)**2/4
    return np.stack((plus, minus, 1-plus-minus), axis=-1)


def handed(projector, start):
    """XYZ against an equally attenuated idle, measured in the imaginary quadrature."""
    w = projector[:, start]/np.linalg.norm(projector[:, start])
    v = w
    for axis in bearings().T[::-1]:
        v = projector @ (axis*v)
    return float(np.linalg.norm(v+1j*w/27)**2/4), float(np.linalg.norm(v-1j*w/27)**2/4)
