"""Price a contact by interference with an empty release on the same wiring."""

from cmath import phase
import json
from math import acos, cos, sin, sqrt

import numpy as np
from scipy.linalg import expm

from . import source as s

TURNS = (1, -1, 1j, -1j)
SETTINGS = ("left", "right", "both", "off")


def words(f, holds, *, extra=(0., 0.), free_store=True):
    """Joint root-return amplitudes, including storage during each holding count.

    Each entry of holds gives one matching per arm or None for held positions.
    The two arms have disjoint support after the two payments on the connector.
    """
    amplitudes = [1.+0j]
    for q in s.CHARGES:
        cost = sum(s.payments(f, q))/s.UNIT
        # The store has lost 'cost' relative to the blank.
        delta = sum(extra)+(0. if free_store else cost)
        amp = np.exp(-1j*len(holds)*delta)
        for side, path in enumerate(s.ARM):
            x = np.eye(len(path), dtype=complex)[0]
            for setting in holds:
                x = expm(-1j*s.transport(f, q, side, setting[side])) @ x
            amp *= x[0]
        amplitudes.append(amp)
    return np.array(amplitudes)


def detector(amplitudes, *, angle=s.RATE, copied=False, tag=5):
    """Unconditional blank reports after unrouting and reversing the pump."""
    if not 1 <= tag <= 5:
        raise ValueError("Choose an occupied word")
    pulse = s.gate(angle)
    weight = abs(pulse[:, 0])**2*amplitudes
    reports = []
    for sign in (1, -1):
        a = weight.copy()
        a[tag] *= sign
        vacuum, loaded = a[0], sum(a[1:])
        if copied:
            reports.append([float(abs(vacuum)**2+abs(loaded)**2)]*4)
        else:
            reports.append([float(abs(turn*vacuum+loaded)**2) for turn in TURNS])
    return np.array(reports)


def contrast(rates):
    diff = rates[0]-rates[1]
    return (diff[0]-diff[1])+1j*(diff[2]-diff[3])


def read(rates, zero):
    norm = contrast(zero)
    if abs(norm) < 1e-10:
        raise ValueError("No coherent empty reference")
    return contrast(rates)/norm


def trace(f, n, setting, *, angle=s.RATE, extra=(0., 0.), free_store=True, tag=5):
    active = dict(left=(0, None), right=(None, 0), both=(0, 0), off=(None, None))
    rates = [detector(words(f, [active[setting]]*j, extra=extra, free_store=free_store),
                      angle=angle, tag=tag) for j in range(n+1)]
    return np.array([read(row, rates[0]) for row in rates])


def prices(active, off):
    """Use just two contact exposures against equally long parked copies."""
    if min(abs(off[1]), abs(off[2])) < .5:
        raise ValueError("Unresolved held root")
    a, b = active[1]/off[1], active[2]/off[2]
    split = a*a-b
    if abs(split) < 1e-10:
        raise ValueError("Missing transfer")
    centre = -phase(split)/2
    z = a*np.exp(1j*centre)
    if not (0 < centre < np.pi/2 and 0 < z.real < 1):
        raise ValueError("Unresolved short branch")
    w = acos(z.real)
    d = z.imag*w/sin(w)
    return dict(centre=centre, half_gap=w, tilt=d, low=centre-w, high=centre+w)


def predict(price, n):
    w = price["half_gap"]
    return np.exp(-1j*n*price["centre"])*(cos(n*w)+1j*price["tilt"]*sin(n*w)/w)


def harvest(f, side):
    """Quench a sharp root, then discharge the upper port into its own qubit.

    The work stores separately resolve the exchange coefficient, the electric
    midpoint and the independently calibrated half splitting. Every branch
    is kept. The qubit records the refunded work.
    """
    h = s.transport(f, -3, side, 0)[:2, :2]
    electric = s.transport(f, -3, side, None)[:2, :2]
    values, basis = np.linalg.eigh(h)
    w = float((values[1]-values[0])/2)
    d = float(np.trace(electric)/2)
    # Index the w ladder by final level 0,1,2. It starts at the middle.
    # The low alternative refunds one rung, the high one consumes one.
    start = np.zeros((2, 3, 2), complex)
    for port in (0, 1):
        start[port, 2-2*port, 0] = basis[0, port].conjugate()
    end = start.transpose(2, 1, 0)
    final = (basis @ end.reshape(2, -1)).reshape(2, 3, 2)
    levels = (abs(end)**2).sum(axis=(0, 2))
    hits = (abs(final)**2).sum(axis=(1, 2))
    odd = float(np.linalg.norm(final[0]-final[1])**2/2)
    refund = float((abs(end[:, :, 1])**2).sum())*2*w
    debit = float(s.RATE+d+w*(levels[0]-levels[2]))
    return dict(store=levels.tolist(), debit=debit, refund=refund, net=debit-refund,
                field=float(np.diag(electric) @ hits), exchange=2*s.RATE*odd,
                locations=hits.tolist(), odd=odd)


def measure(f):
    spectra = {m: trace(f, 7, m) for m in SETTINGS}
    left, right = [prices(spectra[m], spectra["off"]) for m in ("left", "right")]
    errors = [abs(predict(left, j)*predict(right, j)*spectra["off"][j]-spectra["both"][j])
              for j in range(3, 8)]
    return dict(field=f, left=left, right=right, held_error=max(errors),
                work=[harvest(f, side) for side in (0, 1)],
                amplitudes={m: [[z.real, z.imag] for z in col] for m, col in spectra.items()})


if __name__ == "__main__":
    print(json.dumps(dict(source=s.run(), cases=[measure(f) for f in s.FIELDS]),
                     indent=2, allow_nan=False))
