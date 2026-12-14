"""Close the donor exchange without preparing a second odd address carrier."""

import numpy as np

from ...dynamics import Sector
from ..charged_words.words import group
from ..flux_turns import junction, turns
from . import axis


def branch(path, ports):
    """The frame correction is applied to the booked material column on each crossing."""
    s = Sector(junction.EDGES, junction.START, (0, 0, 0))
    i = 0
    actions, bills = [], []
    material = np.eye(5, dtype=complex)
    for k in path:
        j = s.swaps[k, i]
        if i == j:
            raise ValueError("The controlled path missed a vacancy")
        g = turns.command(s, k, i, ports)
        for u in axis.pulses(g):
            material = u @ material
        if np.linalg.norm(material[:4, 4]) > 1e-10:
            raise ValueError("A completed command left the charge sector")
        actions.append(g)
        bills.append(sum(f*f for f in s.fluxes[j]))
        i = j
    if i != 0:
        raise ValueError("Open donor occupation")
    return material, bills, actions


def donors(idle=False):
    """Both inputs are sharp lowers. The measured sign sets the double column."""
    w = group()
    ports = (w.unit,)*3 if idle else turns.sparse()
    a, left, cross = branch(junction.CROSS, ports)
    b, right, back = branch(junction.RETURN, ports)
    if left != right:
        raise ValueError("The route phases differ")
    overlap = np.vdot(b[:, 4], a[:, 4])
    return dict(cross=cross, back=back, bills=left, sign=float(overlap.real),
                difference=float(np.linalg.norm(a[:, 4]-b[:, 4])**2/4))


def compare(x, y):
    """Send the actual address pair through the junction instead of the donor columns."""
    s = Sector(junction.EDGES, junction.START, (0, 0, 0))
    v = np.outer(x, y)
    a, _, _ = junction.arm(s, junction.CROSS, v, turns.sparse())
    b, _, _ = junction.arm(s, junction.RETURN, v, turns.sparse())
    return float(np.linalg.norm(a-b)**2/4)
