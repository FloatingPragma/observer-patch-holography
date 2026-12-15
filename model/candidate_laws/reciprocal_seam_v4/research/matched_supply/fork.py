"""Two projection guides can draw from a common B guide with no record of the choice."""

import numpy as np
from scipy.linalg import expm

from ..open_guide import exchange, spin_plan
from . import complement
from .closed import Closed
from .machine import Machine


def check_ports():
    """Both positive outputs and the shared input meet at an initially empty relay."""
    left = [Machine(2, n, 0, offers=2) for n in range(3)]
    donor = Closed(0, 0)
    changes = []
    for i, j in ((0, 0), (1, 0), (0, 1)):
        k = i+j
        for rail in (0, 1):
            n = (i, j)[rail]
            # Incoming arm R to X has field -3k, the next arm X to B has 3-3k.
            deltas = []
            path = [donor.spine[p] for p in donor.cut]+[left[n].spine[0]]
            writes = ((-3*k, -3*k-3), (3-3*k, -3*k), (3*n, 3*n+3))
            for entry, (before, after) in zip(path, writes, strict=True):
                r = entry.rail
                if (r.move(abs(before)//3, before, after) != abs(after)//3
                        or r.move(abs(after)//3, after, before) != abs(before)//3):
                    raise ValueError("Unpaid junction")
                deltas.append(after**2-before**2)
            v = [3*i, 3*j, -3*k]
            v[rail] += 3
            v[2] -= 3
            if sum(v) or left[n+1].spine[0].fields[0] != v[rail]:
                raise ValueError("The common relay retains a charge")
            changes.append(dict(inputs=(i, j), rail=rail, outputs=v, changes=deltas))
    for k in range(3):
        part = donor.book.left == k
        if not all(np.all(donor.spine[idx].fields[part] == 3*(j-k))
                   for j, idx in enumerate(donor.cut)):
            raise ValueError("The negative guide needs a different connector")
    return changes


class Loaded(exchange.Rails):
    """Retain the two positive rails after tracing a normalized common hole factor."""

    def __init__(self, f):
        super().__init__(f)
        for n in range(3):
            device = Machine(2, n, f, offers=2)
            self.gates[n] = expm(-1j*spin_plan.COUNT*device.generator(0).toarray())


def transfer(f):
    a, b, prep = spin_plan.inputs()
    c = Closed(f, f)
    donor = []
    for far, near in complement.BANKS:
        k = int(far)+int(near)
        x = complement.prepare(c, far, near)
        y = c.evolve(x, k, [spin_plan.COUNT])[0]
        if abs(np.linalg.norm(y)-1) > 1e-10:
            raise ValueError("Hole factor is incomplete")
        holes = np.prod(1-c.book.occupied[:, 8:10], axis=1)
        donor.append(float(abs(y)**2 @ holes))
    rails = Loaded(f)
    actual = rails.series(a, b)
    copied = rails.series(a, b, copy=True)
    control = exchange.Rails(f).series(a, b)
    values = np.arange(5)
    return dict(field=f, hole_joint=donor, residual=float(abs(actual-control).max()),
                contrast=(actual @ values @ exchange.CONTRAST).tolist(),
                copy=(copied @ values @ exchange.CONTRAST).tolist(),
                turn=float(np.vdot(a, b[prep["turn"]]).real))
