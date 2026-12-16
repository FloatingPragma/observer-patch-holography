"""Move one v4 lower from a store with the field active at every comparison."""

from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from ..........dynamics import PHASE_DENOMINATOR, swap_term
from .. import load, read
from . import geometry as geo

CHI = 1/PHASE_DENOMINATOR
HEIGHT, WINDOW = 8, 256
SCHEDULES = ((6, 2), (6, 3), (4, 2))


def across(a):
    """Gradient from the common bottom plane."""
    out = -a
    out[:, 1:] += a[:, :-1]
    return out


def outward(a):
    out = -a
    out[:, :-1] += a[:, 1:]
    return out


@dataclass
class Field:
    """Horizontal electric and side-loop impulse are gradients Dᵀa, Dᵀb."""
    layer: geo.Layer
    lap: sparse.csr_matrix
    gain: float
    a: np.ndarray
    b: np.ndarray
    vertical: np.ndarray

    @classmethod
    def empty(cls, layer, height, weight=6):
        return cls(layer, layer.laplacian(), weight/9,
                   *(np.zeros((layer.divergence.shape[0], height)) for _ in range(3)))

    def full(self):
        horizontal = self.layer.divergence.T @ self.a
        side = self.layer.divergence.T @ self.b
        return np.r_[horizontal.T.ravel(), self.vertical.T.ravel()], side.T.ravel()

    def charge(self):
        return self.lap @ self.a+outward(self.vertical)

    def norm(self):
        diff = across(self.a)-self.vertical
        return (np.sum(self.a*(self.lap @ self.a))+np.sum(self.vertical**2)
                +np.sum((self.b/self.gain-diff/2)*(self.lap @ self.b)))

    def step(self):
        # The horizontal face kick vanishes on this invariant sector.
        for _ in range(2):
            self.b -= (self.gain/2)*(across(self.a)-self.vertical)
            self.a += outward(self.b)/2
            self.vertical -= (self.lap @ self.b)/2

    def transfer(self, site, level, jump):
        """Price the instant of the booked exchange by the local pre-write readings."""
        e = self.vertical[site, level]
        y = -(self.lap @ self.b)[site, level]
        self.vertical[site, level] += jump
        return jump*(2*e+jump-y/2)


def launch(layer, site, target, spacing, height=HEIGHT, weight=6):
    if not 1 <= target <= height or spacing < 1:
        raise ValueError("Check delivery path")
    f = Field.empty(layer, height, weight)
    work, bills, first = 0., [], None
    word = [5]+[0]*height
    for level in range(target):
        current = f.vertical[site, level]
        move = swap_term(word[level], word[level+1], current)
        left, right, jump = move.left, move.right, move.flux-current
        if (left, right) != (0, 5) or abs(jump-3) > 1e-14:
            raise ValueError("Check lower orientation")
        word[level:level+2] = left, right
        price = f.transfer(site, level, jump)
        work += price
        bills.append(price)
        expected = np.zeros_like(f.vertical)
        expected[site, level] = -jump
        for _ in range(spacing):
            f.step()
            if first is None:
                first = f.vertical[site, 0]
            if (np.max(abs(f.charge()-expected)) > 1e-10
                    or abs(f.norm()-work) > 1e-10):
                raise ValueError("Charge or work lost at a field write")
    return f, np.array(bills), first


def surface(layer, site, target, height=HEIGHT):
    """Horizontal solves only. Predict the static response at each height."""
    q = geo.depth(height)
    vals, modes = np.linalg.eigh((q.T @ q).toarray())
    lap = layer.laplacian()
    unit = np.zeros(lap.shape[0])
    unit[site] = -3
    potentials = []
    for v in vals:
        potentials.append(spsolve((lap+v*sparse.eye(len(unit))).tocsc(), unit))
    column = np.array(potentials)[:, site]
    phi = modes @ (modes[target-1]*column)
    return -3*phi[target-1], across(phi[None, :])[0]


def filter_records(f, site, window=WINDOW):
    """Two rectangular averages of raw fields after the last driving interval."""
    weights = np.convolve(np.ones(window), np.ones(window))/window**2
    a, vertical = np.zeros_like(f.a), np.zeros_like(f.vertical)
    for w in weights:
        a += w*f.a
        vertical += w*f.vertical
        f.step()
    horizontal = f.layer.divergence.T @ a
    return np.r_[horizontal.ravel(), vertical.ravel()], vertical[site]


def errors(height, window, work, gain):
    """Norm of the surviving oscillation, including the slowest depth wave."""
    lo = 4*gain*np.sin(np.pi/(4*height+2))**2
    hi = 10*gain
    if not (0 < lo <= hi < 8):
        raise ValueError("Check the two-half-step band")
    return np.sqrt(work/(1-hi/16))/(window**2*(lo/4)*(1-hi/16))


def calibration():
    _, gates, source, _ = read.apparatus()
    if gates != geo.GATES:
        raise ValueError("Different signed field calibration")
    rates = source["BC_rates"]
    output = {}
    for home in geo.HOMES:
        rng = np.random.default_rng([2026120202, home, 43])
        counts = rng.binomial(read.TRIALS, [rates["AB"], *rates["AC"]])
        output[home] = load.calibration(counts)
    return output


def measure(layer, site, target, spacing, weight=6):
    f, bills, first = launch(layer, site, target, spacing, weight=weight)
    work = bills.sum()
    records, profile = filter_records(f, site)
    remainder = errors(HEIGHT, WINDOW, work, f.gain)
    rounding = np.sqrt(len(records))*read.GAIN_ERROR
    observed = np.linalg.norm(np.round(records, 6))
    # The static and oscillating parts are orthogonal even after filtering.
    lower = max(0., max(observed-rounding, 0.)**2-remainder**2)
    upper = (observed+rounding)**2
    if abs(f.norm()-work) > 1e-9:
        raise ValueError("The measuring interval changed total field work")
    return dict(bills=bills, first=first, field=np.array([lower, upper]), work=work,
                column=np.round(profile, 6), tolerance=remainder+read.GAIN_ERROR)


def run():
    layer, prices = geo.build(), calibration()
    for gate, _ in geo.GATES:
        site = layer.owners[gate]
        for target, spacing in SCHEDULES:
            prediction, profile = surface(layer, site, target)
            reading = measure(layer, site, target, spacing)
            if np.max(abs(profile-reading["column"])) > reading["tolerance"]:
                raise ValueError("Unpredicted electric reading")
            print(gate, target, spacing, "static", prediction*CHI, "work", reading["work"]*CHI,
                  "first", reading["first"])
            for home, price in prices.items():
                bounds = reading["field"]*price
                if not bounds[0] <= prediction*CHI <= bounds[1]:
                    raise ValueError("Static prediction failed")
                print(home, *bounds)


if __name__ == "__main__":
    run()
