"""Calibrate charge pulses on the uniform guide using only near comparisons."""

import numpy as np


def signs(x, y):
    """Even rates of a pair of alternatives, with an optional quarter turn."""
    return [abs(x+z*y)**2/2 for z in (1, -1j)]


def local(wait, layers, blank):
    """One sharp hop and three two-sign comparisons per link."""
    output = []
    for j in range(7):
        a = layers[j % 2][:, j]
        sl = slice(j, j+2)
        output.append([abs(a[j+1])**2, *signs(a[j], a[j+1]),
                       *signs(*(wait[sl]/np.sqrt(2))), *signs(*(blank[sl]/np.sqrt(2)))])
    return np.round(output, 13).tolist()


def corrections(rates):
    """Alternate the measured slope sign. The receiving gear never changes."""
    r = np.array(rates)
    if r.shape != (7, 7) or not np.all((0 <= r) & (r <= 1)):
        raise ValueError("Invalid near calibration")
    if np.ptp(r[:, 0]) > 1e-8:
        raise ValueError("Unequal link transfer")
    live, wait, blank = ((2*r[:, 1:]-1).reshape(7, 3, 2) @ np.array([1, 1j])).T
    if np.min(abs(np.array([live, wait, blank]))) < .99:
        raise ValueError("Unresolved order sign")
    delta = -np.angle(wait)
    tilt = np.pi/2-np.angle(live)
    if not (np.max(abs(delta)) < .1 and np.max(abs(tilt)) < .06):
        raise ValueError("Outside calibrated phase band")
    if max(np.ptp(delta), np.ptp(tilt)) > 1e-8:
        raise ValueError("Unequal local phases")
    change = np.r_[0., np.cumsum(delta*(np.arange(7) % 2)*2)]
    angles = np.tile(change/2, (2, 1))
    for j in (1, 3, 5):
        common = (change[j]+change[j+1])/4
        angles[1, j:j+2] = common+tilt[j]*np.array([-1, 1])
    undo = np.exp(-1j*np.r_[0., np.cumsum(np.angle(blank))])
    return np.exp(1j*angles), undo


def apply(layers, positions, correction):
    """Phase before and after each visit. Both phases have the same sign."""
    gates, _ = correction
    u = np.eye(len(positions))
    for layer, gate in zip(layers, gates, strict=True):
        z = gate[positions]
        u = (z[:, None]*layer*z) @ u
    return u


def undo_blank(phase, positions, n, correction):
    _, undo = correction
    if n > 0:
        undo = undo.reshape(4, 2)[::-1].ravel()
    return phase*undo[positions]**max(1, abs(n))
