"""Predict station signs without opening any detector outcome."""
import numpy as np

from ...unison_loom import reader
from .. import clock
from .apparatus import STRENGTH

I = np.eye(5)
START = np.outer(reader.RESET, reader.RESET.conj())
FIXED = np.pad(clock.AXIS, ((0, 2), (0, 2)))
HIGH = np.diag([0, 0, 0, 1, 1])
LOW = I-FIXED-HIGH
AXES = np.stack([reader.RESET, reader.RESET*np.array([1, 1, 1, 1j, 1])])
PLUS = AXES[:, :, None]*AXES[:, None, :].conj()
COHERENCE = np.sqrt(1-STRENGTH**2)
CONTROLS = ('reset', 'dephase', 'no_link', 'stopped', 'per_crossing', 'other_turn')
MARGIN = 1.e-6


def turn(low, high):
    return (FIXED + LOW*np.exp(-1j*np.asarray(low))[..., None, None]
            + HIGH*np.exp(-1j*np.asarray(high))[..., None, None])


def reference(spindle):
    return (clock.LOW, clock.RHO*clock.LOW) if spindle else (0., clock.LOW)


def weak(rho, axis):
    """Sum over both signs of the square-root instrument."""
    diagonal = axis @ rho @ axis + (I-axis) @ rho @ (I-axis)
    return COHERENCE*rho+(1-COHERENCE)*diagonal


def chances(trips, low, high, control=None):
    """One row per trip of equal length. One column per angle pair."""
    if control not in (None, *CONTROLS[:-1]):
        raise ValueError('unknown transport')
    spin = turn(low, high).reshape(1, -1, 5, 5)
    rho = START
    for t, steps in enumerate(zip(*(r.steps for r in trips), strict=True)):
        u = np.stack([s.bare if control == 'no_link' else s.operator for s in steps])
        rotations = spin
        if control in ('stopped', 'per_crossing'):
            n = np.asarray([s.crossings for s in steps])
            k = (n == 0) if control == 'stopped' else np.maximum(1, n)
            rotations = turn(low*k, high*k)[:, None]
        step = u[:, None] @ rotations
        rho = step @ rho @ reader.adjoint(step)
        axes = PLUS[[s.home % 2 for s in steps], None]
        if t < len(trips[0].steps)-1:
            active = [s.read for s in steps]
            if control == 'reset':
                rho[active] = START
            else:
                rho[active] = weak(rho[active], axes[active])
                if control == 'dephase':
                    rho[active, :, :3, 3:] = 0
                    rho[active, :, 3:, :3] = 0
    p = (axes*rho.swapaxes(-1, -2)).sum(axis=(-1, -2)).real
    if (not np.isfinite(p).all() or np.min(p) < -1.e-8 or np.max(p) > 1+1.e-8
            or np.max(abs(rho.trace(axis1=-1, axis2=-2)-1)) > 1.e-8):
        raise ArithmeticError('unstable predicted probability')
    return p.clip(0, 1)


def forecasts(trips, spindle):
    out = {}
    for control in (None, *CONTROLS):
        low, high = reference(spindle != (control == 'other_turn'))
        change = None if control == 'other_turn' else control
        out[control or 'reference'] = chances(trips, low, high, change)[:, 0]
    return out


def scores(predictions, plus):
    p = predictions['reference'].clip(MARGIN, 1-MARGIN)
    return {key:np.log(np.where(plus, p, 1-p) /
                       np.minimum(1, np.where(plus, q, 1-q)+MARGIN))
            for key, q in predictions.items() if key != 'reference'}
