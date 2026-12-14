"""One local transfer with a coarse neutral supply and an independent fine dial."""

from math import pi, sqrt

import numpy as np
from scipy.linalg import eigh

from ..internal_charge.balance import supply
from ..internal_charge.contacts import RATE, SITES
from . import banks

TICKS = range(25)


def neutral(j):
    """High sector compares the two phases. Low sector uses zero on both paths."""
    if not 0 <= j <= 256 or not float(16*j).is_integer():
        raise ValueError("Use a nonnegative dial reading in the first quadrant")
    v = np.ones(2)/sqrt(2)
    price, h = 0., np.zeros((2, 2), complex)
    for sign in (-1, 1):
        a = np.exp(1j*sign*j*pi/512)
        h += RATE*np.array([[1., -a], [-a.conjugate(), 1.]])
        price += RATE*abs(v[0]-a*v[1])**2
    if np.linalg.norm(h @ v-price*v) > 1e-12:
        raise ValueError("Unsharp calibration")
    return float(price)


class Contact:
    """The selected store occupation switches the complete battery record."""

    def __init__(self, s, hole=False, site=0):
        if s.dim != 2 or not 0 <= site < SITES:
            raise ValueError("Select one address and the isolated route pair")
        if abs(s.price-s.store) > 1e-12:
            raise ValueError("Use matched guide and store prices for this meter")
        self.coarse = sum(supply(0))
        self.hole = hole
        self.s = s
        self.coupling = np.zeros(s.h.shape[0])
        self.x = 2*(site+SITES*int(hole))
        self.coupling[self.x] = RATE/256
        v = banks.launches(s)
        ref = np.pad(v["ref"], ((0, 1), (0, 0)))
        other = np.pad(v["hole" if hole else "extra"], ((0, 1), (0, 0)))
        filled = ref if hole else other
        parked = np.column_stack([other if hole else ref, np.eye(len(ref))[:, -1]])
        self.initial, self.target = (filled, parked) if hole else (parked, filled)
        self.common = parked[:, :-1]
        self.rest = filled[:, 0 if hole else -1]

    def flags(self, out, fine):
        """Separate binary readings on replicas of the same complete transfer."""
        exposure = out @ out.conj().T
        common = self.common.conj().T @ out
        rest = self.rest.conj() @ out
        # All common modes filled. Separately, all particles in the union
        # of those modes, the selected stationary one and the store.
        enrolled = np.vstack([common, rest, out[-1]])
        vacancy = 1-np.linalg.det(common @ common.conj().T).real
        outside = 1-np.linalg.det(enrolled.conj().T @ enrolled).real
        z = np.vdot(rest, rest).real
        b = exposure[-1, -1].real
        signs = [np.linalg.norm(out[self.x]+i*out[-1])**2/2 for i in (1, -1)]
        return [float(v) for v in (fine/(4*RATE), b if self.hole else 1-b,
                                    1-z if self.hole else z, *signs, vacancy, outside)]

    def transfer(self, j, reverse=False, duration=4096):
        fine = neutral(j)
        signed = -fine if self.hole else fine
        h = np.pad(self.s.h.toarray(), ((0, 1), (0, 1)))
        h[-1, -1] = self.s.store+self.s.cost+self.coarse+signed
        h[-1, :-1] = h[:-1, -1] = self.coupling
        x, v = eigh(h)
        initial, target = self.initial, self.target
        if reverse:
            initial, target = target, initial
        out = (v*np.exp(-1j*duration*x)) @ (v.conj().T @ initial)
        success = abs(np.linalg.det(target.conj().T @ out))**2
        diff = out @ out.conj().T - initial @ initial.conj().T
        change = float(diff[-1, -1].real)
        guide = np.trace(self.s.h @ diff[:-1, :-1]).real
        switch = -2*np.vdot(self.coupling, diff[:-1, -1]).real
        field = float(-self.s.price*change)
        work = dict(field=field, contacts=float(guide-field), store=float(self.s.store*change),
                    idle=float(self.s.cost*change),
                    coarse=float(self.coarse*change), fine=float(signed*change))
        return dict(tick=j, calibration=fine, success=float(success), transfer=abs(change),
                    flags=None if reverse else self.flags(out, fine),
                    work=work, switch=float(switch), residual=float(sum(work.values())-switch))

    def scan(self):
        points = [self.transfer(j) for j in (range(49) if self.s.signed else TICKS)]
        coarse = max(points, key=lambda a: a["success"])["tick"]
        points.extend(self.transfer(coarse+i/16) for i in range(-15, 16) if i and 16*coarse+i >= 0)
        peak = max(points, key=lambda a: a["success"])
        return dict(points=points, coarse=coarse, peak=peak,
                    reverse=self.transfer(peak["tick"], reverse=True))
