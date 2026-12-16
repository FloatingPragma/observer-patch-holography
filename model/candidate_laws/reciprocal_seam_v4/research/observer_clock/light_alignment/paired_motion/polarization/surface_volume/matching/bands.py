"""Infer a charged line from the complete neutral stencil and a contact price."""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq

from ....bulk import repeat


def partner(L, flat=False):
    """The paid sites are the kernel of this primitive character modulo L³."""
    if not isinstance(L, int) or L < 1:
        raise ValueError("Positive integral digit size required")
    if flat:
        return np.array([0, -1, 1])
    return np.array([-L, -1-L**2, 1])


def folded(pattern, L, pitch, flat=False):
    n = L**3
    # In each row store coefficients of X, three derivative matrices and beta.
    # Work in blocks to avoid allocating a large wave table.
    base = repeat.BASIS @ np.asarray(pitch)
    out = np.zeros((n, 5))
    shift = partner(L, flat)
    for i in range(0, n, 8192):
        j = np.arange(i, min(i+8192, n))
        angles = (base + 2*np.pi*((j[:, None]*shift) % n))/n
        t = angles @ pattern.directions.T
        out[j, 0] = np.sin(t/2)**2 @ pattern.rate
        out[j, 1:4] = np.sin(t) @ (pattern.rate[:, None]*pattern.steps)/2
    return out


@dataclass
class Reduction:
    free: np.ndarray
    price: float

    def __post_init__(self):
        if self.price <= 0 or not np.isfinite(self.price):
            raise ValueError("Positive terminal orientation required")
        self.n = len(self.free)
        self.fold = self.free[1:]
        self.square = (self.fold**2).sum(axis=1)
        self.edge = self.n*np.sqrt(self.square.min(initial=np.inf))

    def local(self, energy):
        """Scalar and five Clifford coefficients of the folded inverse and slope."""
        e = energy/self.n
        if abs(energy) >= self.edge:
            raise ValueError("Neutral pole in the comparison window")
        w = 1/(self.square-e*e)
        g = np.r_[e*w.sum(), w @ self.fold]/self.n
        dw = 2*e*w*w
        dg = np.r_[w.sum()+e*dw.sum(), dw @ self.fold]/self.n**2
        return g, dg

    def effective(self, energy):
        g, dg = self.local(energy)
        g[-1] += 1/self.price
        # (a I + b.Gamma)^(-1) = (-a I + b.Gamma) / (b²-a²).
        g[0] *= -1
        dg[0] *= -1
        denom = g[1:] @ g[1:]-g[0]**2
        if denom <= 0:
            raise ValueError("Singular charged complement")
        slope = 2*(g[1:] @ dg[1:]-g[0]*dg[0])
        t = g/denom
        return t+np.r_[0., self.n*self.free[0]], (dg-t*slope)/denom

    def line(self, sign, cutoff):
        def residual(e):
            h, _ = self.effective(e)
            return e-h[0]-sign*np.linalg.norm(h[1:])

        e = brentq(residual, *sorted((0., sign*cutoff)), xtol=1e-15)
        h, dh = self.effective(e)
        axis = sign*h[1:]/np.linalg.norm(h[1:])
        norm = 1-dh[0]-axis @ dh[1:]
        if norm < 1-1e-12:
            raise ValueError("Negative satellite weight")
        # A B-seat trial and the symmetric A+B trial, first tag in both cases.
        return dict(energy=e, retained=1/norm, weight=(1+axis[[-1, 0]])/(2*norm))

    def pair(self, cutoff=.09):
        # The scalar part increases from zero. The normal component 1/m
        # alone keeps the complementary inverse nonsingular throughout.
        if self.local(cutoff)[0][0]*self.price >= 1:
            raise ValueError("Contact inverse may vanish")
        plus, minus = [self.line(sign, cutoff) for sign in (1, -1)]
        tail = 1-plus["weight"]-minus["weight"]
        if min(tail) < -1e-12:
            raise ValueError("Unphysical low overlap")
        return dict(positive=plus, negative=minus, tail=np.maximum(0., tail))


def read(pattern, L, pitch, price, flat=False):
    band = Reduction(folded(pattern, L, pitch, flat), price)
    return dict(**band.pair(), high_floor=band.edge if L > 1 else None,
                local_x=band.local(0.)[0][1])
