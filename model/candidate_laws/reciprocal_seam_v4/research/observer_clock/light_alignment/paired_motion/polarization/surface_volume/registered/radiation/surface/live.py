"""Remove a single live AB exchange from the subsequent electric return."""

from fractions import Fraction
from functools import cache
from math import asinh, exp, pi, sqrt

import numpy as np
from numpy.polynomial.hermite_e import hermegauss
from scipy import sparse

from ..........openwave.row_26 import q_strip
from . import plate, returns, sphere

ERROR = 1e-10
RATE = 1/256
STOPS = 1152


@cache
def incident():
    """Replay the four native sharp closures through the two pilot signs."""
    q = q_strip.q
    app, homes, panel, ids = q.apparatus()
    chart = app.chart
    ab = homes["A"], homes["B"]
    if ab != q_strip.PULSES[1] or app.faces["runs"]["level202-r3000"] != q_strip.MANIFEST:
        raise ValueError("Check pilot address or release")
    bank = []
    for label, idx in zip(q.NAMES, ids, strict=True):
        electric = q.sharp(homes, panel, idx, False)
        first, flux = q.fb.step(chart, (electric, [Fraction()]*len(chart.area)))
        means = []
        for sign in (1, -1):
            shifted = flux.copy()
            shifted[12] += sign  # Q
            shifted[1] -= sign   # BK
            means.append(q.fb.step(chart, (first, shifted))[0][ab])
        if means[0]-means[1] != 2:
            raise ValueError("Recheck the signed incident pilot")
        bank.append((label, tuple(map(float, means))))
    return tuple(bank)


def profiles(order=48):
    """Signed final and integrated A currents on four opposed-pulse preparations."""
    x, weights = hermegauss(order)
    weights /= sqrt(2*pi)
    for width in (3, 6, 30):
        for label, means in incident():
            jump = 4 if "A" in label else -4
            profile = np.zeros(2)
            for sign, mean in zip((1, -1), means, strict=True):
                field = mean+width*x
                omega = np.hypot(pi/4, jump*(field+jump/2)/108)
                factor = weights*(pi/(4*omega))**2
                final = factor @ np.sin(omega)**2
                integrated = factor @ (1-np.sinc(2*omega/pi))/2
                profile += sign*jump*np.array([final, integrated])/2
            yield label, width, profile


def columns(sheet):
    """Two impulse histories from the link and face shears, including static links."""
    a, b = sheet.group[sheet.i], sheet.group[sheet.j]
    count = len(a)
    k = np.arange(count)
    c = sparse.coo_matrix((np.r_[np.ones(count), -np.ones(count)],
                           (np.r_[a, b], np.r_[k, k])),
                          shape=(len(sheet.area), count)).tocsr()
    r = sheet.current[:, 0]
    gate = np.flatnonzero((r[a]*r[b]) < 0)[0]
    e = np.zeros((count, 2))
    e[gate, 0] = r[a[gate]]
    if not np.array_equal(c @ e[:, 0], r):
        raise ValueError("Check AB direction")
    z = np.zeros((len(r), 2))
    z[:, 1] = -r/(9*sheet.area)
    e += c.T @ z
    data = np.zeros((STOPS, 2))
    for t in range(STOPS):
        data[t] = r[a[gate]]*e[gate]
        z -= (c @ e)/(9*sheet.area[:, None])
        e += c.T @ z
    return data


def recover(records, charge, drop, rate):
    """Use only the first holder's current, gate history and the local one-write drop."""
    if drop <= 0 or rate <= 0 or len(records) < 1:
        raise ValueError("Check calibration and writes")
    z = exp(-2*asinh(sqrt(rate)/6))
    c = (1-z)/z
    dwell = (charge-records[0])/drop
    width = 2*ERROR/drop
    denom = charge+c*dwell
    err = ERROR+c*width
    if abs(denom) <= err or abs(charge) <= ERROR:
        raise ValueError("Unresolved current")
    lim = sqrt(1.5)*(abs(charge-dwell)+abs(dwell)+ERROR+2*width)
    observed = (1-z)*(records @ z**np.arange(len(records)))
    tail = ERROR+lim*z**len(records)
    response = (charge-observed)/denom
    radius = (ERROR+tail+abs(response)*err)/(abs(denom)-err)
    return response, radius, (charge-observed)/charge


def compare(sheet, drop):
    direct = returns.response(sheet, RATE)["add"]
    inputs = columns(sheet)
    comparisons = []
    for label, width, profile in profiles():
        readings = np.round(inputs @ profile, 10)
        n = round(float(profile[0]), 10)
        a, b = [recover(readings, n, drop, k*RATE) for k in (1, 2)]
        estimate = (a[0]-b[0])/RATE
        radius = (a[1]+b[1])/RATE
        raw = (a[2]-b[2])/RATE
        comparisons.append((label, width, abs(estimate-direct), radius, abs(raw-direct)))
    return comparisons


def calibration(chart, gates):
    r = returns.measured(chart, gates)["add"]
    return r[0, 0]-r[1, 0]


def run():
    chart, gates, patch = plate.apparatus()
    drop = calibration(chart, gates)
    for name, sheet in (
        ("plate", plate.extend(patch, 32)),
        ("layered", plate.extend(patch, 32, volume=True)),
        ("sphere", sphere.build(5, patch)),
        ("ballots", sphere.build(5, patch, 2026120202)),
    ):
        yield name, compare(sheet, drop)


if __name__ == "__main__":
    for key, rows in run():
        print(key, max(r[2] for r in rows), max(r[3] for r in rows), min(r[4] for r in rows))
