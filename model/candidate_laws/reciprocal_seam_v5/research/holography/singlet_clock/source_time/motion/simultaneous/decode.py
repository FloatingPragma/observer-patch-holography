"""Infer the clock distribution and timed motion from Y counts with no field key."""

from dataclasses import dataclass
import json
from pathlib import Path

from flint import acb, arb, ctx
import numpy as np

from .. import reader

HERE = Path(__file__).parent


def read(level):
    return json.loads((HERE / f"L{level}.json").read_bytes())


def calibration(row, e):
    """Measure each node and its independent contrast before any timed trial."""
    base, step, long_step, single, long_single = [[arb(float(p), e) for p in times]
                                                for times in row]
    j = int(abs(base[3]-base[2]).mid() > abs(base[2]-base[1]).mid())
    p, q, r, s = base[j:j+4]
    if 0 in r-q:
        raise ValueError("Unresolved charge fringe")
    c = (s-r+q-p)/(2*(r-q))
    if not abs(c) < .6:
        raise ValueError("Insufficient quadrature")
    ref = reader.quadrature(base, c)
    delta = reader.phase([step, long_step], ref, c)
    omega = reader.phase([single, long_single], ref, c)
    cosine = delta.cos()
    if not cosine.overlaps(c):
        raise ValueError("Inconsistent terminal delay")
    node = acb(0, omega).exp()
    z = complex(node.mid())
    return float(cosine), float(abs(cosine-float(cosine)).upper()), z, float(abs(node-z).upper())


@dataclass(frozen=True)
class Flight:
    mass: np.ndarray
    value: np.ndarray
    radius: np.ndarray
    coefficient_error: float

    def lists(self, period, first, last, *, shift=0):
        """One comparison later is available on an independent bank at each tick."""
        indices = period*np.arange(first, last+1)+shift
        if indices.min() < 2 or indices.max() > 2*len(self.mass)+1:
            raise ValueError("Date outside bank")
        rows = indices//2-1
        if np.any(self.mass[rows] <= self.coefficient_error):
            raise ValueError("Unresolved tick probability")
        def select(a):
            return a.reshape(len(self.mass), 2, -1)[rows, indices % 2]
        return select(self.value), select(self.radius)


def resolve(calibrations, scans, n, size):
    if not 1 <= size <= 160 or 2*len(scans) < size:
        raise ValueError("Insufficient clock settings")
    raw, signals = np.array(calibrations)/n, np.array(scans)/n
    if not all(np.all((v >= 0) & (v <= 1)) for v in (raw, signals)):
        raise ValueError("Invalid frequencies")
    e = reader.allowance(n)
    with ctx.workprec(96):
        marks = [calibration(row, e) for row in raw]
    c, dc, z, dz = map(np.array, zip(*marks, strict=True))
    ref = reader.fringe(raw[:, 0, :4], c)
    if np.min(abs(ref)) < .8 or np.max(abs(c)+dc) >= .6 or size*max(dz) > .01:
        raise ValueError("Unresolved calibration")
    value = reader.fringe(signals, c[:, None])/ref[:, None]
    error = 2*np.hypot(2*e, (2*e*(1+abs(c))+2*dc)/.8)/abs(ref)
    error += size*dz*(1+dz)**(size-1)
    basis = np.cumprod(np.broadcast_to(z[:, None], (len(z), size)), axis=1)
    matrix = np.vstack((basis.real, basis.imag))
    rhs = np.vstack((value.real, value.imag))
    inv = np.linalg.pinv(matrix)
    residual = np.linalg.norm(inv @ matrix-np.eye(size), np.inf)
    if not (np.linalg.norm(inv, np.inf) < 3 and residual < 1e-10):
        raise ValueError("Insufficient independent phases")
    result = inv @ rhs
    bound = max(abs(inv) @ np.tile(error, 2))+residual+1e-9
    mass = result[:, 0]
    joint = result[:, 1:]
    if (mass.min() < -bound or mass.sum() > 1+size*bound or
            joint.min() < -bound or (joint-mass[:, None]).max() > 2*bound):
        raise ValueError("Incompatible clock and motion")
    good = mass > bound
    p = np.zeros_like(joint)
    radius = np.full_like(joint, np.inf)
    p[good] = joint[good]/mass[good, None]
    upper = np.minimum(1., (joint[good]+bound)/(mass[good, None]-bound))
    radius[good] = bound*(1+upper)/mass[good, None]+1e-11
    return Flight(mass, p, radius, bound)


def experiment(data):
    return resolve(data["calibration"], data["scans"], data["copies"], data["pairs"])


if __name__ == "__main__":
    for level in (202, 4):
        data = read(level)
        result = experiment(data)
        print(level, result.coefficient_error, result.mass.sum(), data["missed"]/data["copies"])
