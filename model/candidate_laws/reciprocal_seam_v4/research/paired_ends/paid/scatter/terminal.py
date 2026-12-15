"""Identify the charge on the reflected sector and interfere two independent releases."""

import numpy as np

from ... import guide
from .. import detector, read
from ..packet import rotation
from . import collision as c, inference as f


def terminal(rng, n, side, control):
    """Separate copies for field, turn order and the two charge outputs."""
    w, _, _ = c.experiment(n, c.PITCHES[2], control)
    _, q = c.aperture(c.PITCHES[2])
    reflected = w[1, q < 0]
    b = reflected.sum()
    third = side*guide.CHARGE_THIRDS[5]
    field = np.array([1., -1.])
    change = ((field+third)**2-field**2)/guide.PHASE_DENOMINATOR
    cut = (1+b*np.sin(change))/2
    axes = rotation.axes(n, c.CONTROLS[control].get("speed", c.bank.SLOPE))
    order = b*(1-rotation.order(axes)**(side % 2))/2
    plus = c.bank.PLUS
    turned = axes[0] @ axes[1] @ plus
    # Trace the outgoing mark separately on each side. Different recoil
    # momenta have orthogonal mark records. Both directions of charge are
    # compared to another delivery of the SAME sign.
    matched = np.sum(reflected**2)
    separated = [(b*b+matched*abs(plus.conj() @ spin)**2)/2 for spin in (plus, turned)]
    return dict(cut=rng.binomial(detector.TRIALS, cut),
                order=rng.binomial(detector.TRIALS, [order, 0., b/2]),
                separated=rng.binomial(detector.TRIALS, separated))


def identify(data, held, electric):
    _, q = c.aperture(c.PITCHES[2])
    back = f.binary(held["colour"], (2, len(q)))[1, q < 0]
    b = np.sum(back)
    e = f.ERROR
    if b <= e:
        raise read.Unresolved("Need resolved reflection")
    hit = f.binary(data["cut"], (2,))
    shifts = np.array([(2*hit-1+2*e*i)/(b+e*j) for i in (-1, 1) for j in (-1, 1)])
    k, dk = electric
    if np.max(abs(shifts)) >= 1 or not 0 <= dk < k:
        raise read.Unresolved("Electric reference or phase unresolved")
    phases = np.arcsin(shifts)
    lo, hi = phases.min(axis=0), phases.max(axis=0)
    thirds = [(x-y)/(4*g) for x, y in ((lo[0], hi[1]), (hi[0], lo[1]))
              for g in (k-dk, k+dk)]
    order = f.binary(data["order"], (3,))
    sep = f.binary(data["separated"], (2,))
    # Each bin is separately covered. Enclose sums of squares by
    # 2 e times the observed sum plus the number of bins times e².
    forecast = (b**2+np.array([back @ back, 0.]))/2
    radius = 2*b*e+(len(back)+1)*e**2/2+e
    return dict(thirds=[min(thirds), max(thirds)], order=order,
                order_matches=np.max(abs(order-[b, 0., b/2])) <= 2*e,
                split=sep, forecast=forecast, tolerance=radius,
                split_matches=np.max(abs(forecast-sep)) <= radius,
                excludes_product=sep[0]-forecast[1] > radius)
