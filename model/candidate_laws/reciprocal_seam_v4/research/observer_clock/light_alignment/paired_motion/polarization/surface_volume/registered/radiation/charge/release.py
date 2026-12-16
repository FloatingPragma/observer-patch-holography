"""One lower released with its equilibrium field, at the registered exchange rate."""

from math import asin, pi, sqrt

import numpy as np
from scipy.linalg import expm
from scipy.sparse.linalg import cg

from ..........dynamics import RATE
from .. import load, read
from . import geometry as geo
from . import transport as drive

SIZE = 8191
PITCH = pi/16
TIME = 4


def calibrate(home, stream):
    rates = read.apparatus()[2]["BC_rates"]
    rng = np.random.default_rng([2026120202, home, stream])
    hits = rng.binomial(read.TRIALS, [rates["AB"], *rates["AC"]])
    price = load.calibration(hits)
    p = hits[0]/read.TRIALS
    rate = np.arcsin(np.sqrt(p+np.array([-1., 1.])*read.ERROR/2))
    return rng, price, rate


def equilibrium(layer, site, height=drive.HEIGHT):
    """Prepare a ground field for each height using the full product solve."""
    d, horizontal, side = geo.product(layer, height)
    positions = site+np.arange(height)*layer.divergence.shape[0]
    cost = np.zeros(height)
    fields = []
    matrix = d @ d.T
    for j, k in enumerate(positions):
        rhs = np.zeros(d.shape[0])
        rhs[k] = -3
        potential, status = cg(matrix, rhs, rtol=2e-13)
        electric = d.T @ potential
        if status or np.max(abs(d @ electric-rhs)) > 1e-10:
            raise ValueError("Check store and owner charges")
        if np.max(abs(horizontal @ electric)) > 1e-10 or np.max(abs(side @ electric)) > 1e-10:
            raise ValueError("Unpaid oscillating field")
        fields.append(electric)
        cost[j] = electric @ electric
    return cost, np.array(fields), height*layer.divergence.shape[1]+positions


def path(layer, site):
    h = drive.HEIGHT
    lap = np.diff(np.eye(h), axis=0)
    lap = lap.T @ lap
    costs, fields, taps = equilibrium(layer, site)
    wave = np.eye(h)[:, 5]
    start = costs[5]*drive.CHI
    operator = RATE*lap+np.diag(drive.CHI*costs)
    # Independent generator simulation by spectral expansion.
    modes, vectors = np.linalg.eigh(operator)
    after = vectors @ (np.exp(-3j*modes)*(vectors.T @ wave))
    probabilities = abs(after)**2
    kinetic = RATE*np.vdot(after, lap @ after).real
    final = probabilities @ costs*drive.CHI
    incoming = RATE*lap[5, 5]
    if abs(start+incoming-final-kinetic) > 1e-11:
        raise ValueError("Switch account")
    nominal, profile = zip(*(drive.surface(layer, site, t) for t in range(1, h+1)),
                           strict=True)
    observed = {}
    for home in geo.HOMES:
        rng, price, rate = calibrate(home, 44)
        predicted = np.diag(price.mean()*np.array(nominal))+rate.mean()*lap
        forecast = abs(expm(-3j*predicted) @ wave)**2
        pad = 3*(np.ptp(price)*max(nominal)+4*np.ptp(rate))
        reports = rng.multinomial(read.TRIALS, probabilities)/read.TRIALS
        difference = probabilities @ fields[:, taps]-fields[5, taps]
        test = (forecast-wave) @ np.array(profile)
        observed[home] = dict(occupancy=reports[5], error=max(abs(reports-forecast)),
                              radius=pad+read.ERROR/2,
                              electric=max(abs(np.round(difference, 6)-test)),
                              limit=pad*np.max(np.abs(profile))+read.GAIN_ERROR)
    return dict(start=start, work=incoming, recovered=kinetic, final=final,
                stay=probabilities[5], comparisons=observed)


def fringe():
    """Finite-support input on the line. Pad beyond the analytic hopping tail."""
    j = np.arange(1, SIZE+1)
    wave = sqrt(2/(SIZE+1))*np.sin(pi*j/(SIZE+1))*np.exp(1j*PITCH*j)
    k = 2*pi*np.fft.fftfreq(2**14)
    spectrum = np.fft.fft(wave, len(k), norm="ortho")
    return abs(spectrum)**2 @ np.exp(-2j*TIME*RATE*(1-np.cos(k)))


def recoil(home, first):
    rng, price, rate = calibrate(home, 45)
    amplitude = fringe()
    hits = rng.binomial(read.TRIALS, (1+np.array([amplitude.real, amplitude.imag]))/2)
    angle, err, contrast = read.read(hits)
    # Taylor remainder of the momentum average about the central pitch.
    width = 4*np.sin(pi/(2*SIZE+2))**2
    bias = width*(TIME*rate[1]+2*(TIME*rate[1])**2)+2e-12
    shape = 4*TIME*np.sin(PITCH/2)**2
    radius = err+asin(bias)
    if -angle-radius <= 0 or shape*rate[1]+radius >= pi:
        raise ValueError("Phase branch unresolved")
    seen = (-angle+np.array([-radius, radius]))/shape
    coefficient = 2*seen
    raw = (round(float(first), 6)+np.array([-1, 1])*read.GAIN_ERROR)/3
    # First response on a degree-three source is 1−9x/4+15x²/16.
    a = (2.25-np.sqrt(2.25**2-3.75*(1-raw)))/1.875
    if not 0 < min(a) <= max(a) < .8:
        raise ValueError("Outside the calibrated field branch")
    mass = a[::-1]/coefficient[::-1]
    return dict(rate=rate, seen=seen, contrast=contrast, speed2=a[::-1],
                from_recoil=mass, price=price)


if __name__ == "__main__":
    chart = geo.build()
    for gate, _ in geo.GATES:
        site = chart.owners[gate]
        print(gate, path(chart, site))
    first = drive.launch(chart, chart.owners[geo.GATES[0][0]], 1, 1)[2]
    for home in geo.HOMES:
        print(home, recoil(home, first))
