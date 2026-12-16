"""Infer a gap from relative angles on a general packet, without choosing a pitch."""

from math import comb, log, sqrt

import numpy as np
from scipy.fft import dct

COPIES = 2**38
RISK = .0001
STOP = 16
HELD = 11
NODES = 800
BOUND = 1.2
ROUND = 2e-8


def interpolate(q, inputs, limit, times, shift, hold=None, nodes=NODES, work=False):
    """Apply functions of QQ* by the Chebyshev recurrence on the measured chart.

    The first column is for calibration and the optional second for a held
    detector. Return the overlaps at the requested stops and the held column.
    """
    t = np.arange(nodes)
    x = limit**2*np.cos(np.pi*(t+.5)/(2*nodes))**2
    delta = np.sqrt(x+shift**2)-shift
    # Forward convention in the interferometer is exp(-i H t).
    signals = np.exp(-1j*np.outer(delta, times))
    if work:
        signals = np.column_stack((signals, delta, shift**2/(delta+shift)))
    columns = inputs[:, None] if inputs.ndim == 1 else inputs
    if hold is not None:
        signals = np.column_stack((signals, np.exp(-1j*hold*delta)))
    c = dct(signals, axis=0, type=2)/nodes
    c[0] /= 2
    prev = columns
    adj = q.conj().T.tocsr()

    def scale(u):
        return (2/limit**2)*(q @ (adj @ u))-u

    wave = scale(prev)
    moments = np.empty(nodes, complex)
    moments[0] = np.vdot(columns[:, 0], prev[:, 0])
    moments[1] = np.vdot(columns[:, 0], wave[:, 0])
    if hold is not None:
        out = c[0, -1]*prev[:, -1]+c[1, -1]*wave[:, -1]
    for j in range(2, nodes):
        prev, wave = wave, 2*scale(wave)-prev
        moments[j] = np.vdot(columns[:, 0], wave[:, 0])
        if hold is not None:
            out += c[j, -1]*wave[:, -1]
    if hold is not None:
        np.testing.assert_allclose(np.vdot(out, out), 1., atol=ROUND, rtol=0)
        return moments @ c[:, :-1], out
    return moments @ c


def neutral(q, v, times):
    """Direct Taylor evaluation of the B block of the neutral two-rail release."""
    adj = q.conj().T.tocsr()
    # Taylor expansion over each count.
    a, b = np.zeros_like(v), v.copy()
    samples = []
    for _ in range(max(times)):
        x, y = a, b
        a, b = a.copy(), b.copy()
        for order in range(1, 21):
            x, y = (-1j/order)*(adj @ y), (-1j/order)*(q @ x)
            a += x
            b += y
        samples.append(np.vdot(v, b).real)
    return np.array(samples)[np.asarray(times)-1]


def basis():
    # Coefficients in z = exp(i theta). x = sin^2(theta/2).
    x = np.array([-.25, .5, -.25])
    square = np.zeros(2*STOP+1)
    first = np.zeros_like(square)
    p = np.ones(1)
    for n in range(1, STOP+1):
        a = 2*4**n/(n*n*comb(2*n, n))
        s = slice(STOP-n, STOP+n+1)
        first[s] += n*a/4*np.convolve(p, [-.5, 0., .5])
        p = np.convolve(p, x)
        square[s] += a*p
    return 2*first[STOP+1:], square[STOP], 2*square[STOP+1:]


def draw(rng, probability):
    if np.min(probability) < -1e-10 or np.max(probability) > 1+1e-10:
        raise ValueError("Check detector calibration")
    return rng.binomial(COPIES, np.clip(probability, 0., 1.))


def pad():
    return sqrt(log(2/RISK)/(2*COPIES))


def angle_data(rng, charged, blank):
    return dict(cos=draw(rng, (1+charged.real)/2),
                sin=draw(rng, (1-charged.imag)/2),
                neutral=draw(rng, (1+blank)/2))


def infer(counts):
    """No price, matrix, address, momentum or charge sign enters the inversion."""
    a, intercept, b = basis()
    sine = a @ (2*counts["sin"]/COPIES-1)
    cost = intercept+b @ (2*counts["cos"]/COPIES-1)
    ref = intercept+b @ (2*counts["neutral"]/COPIES-1)
    x = np.sin(BOUND/2)**2
    e1 = np.linalg.norm(a, 1)*(2*pad()+ROUND)+x**STOP/(1-x)
    e2 = np.linalg.norm(b, 1)*(2*pad()+ROUND)+4*x**(STOP+1)/(1-x)
    if sine <= e1 or ref-cost <= 2*e2:
        raise ValueError("No resolved positive inertia")
    lo = (ref-cost-2*e2)/(2*(sine+e1))
    hi = (ref-cost+2*e2)/(2*(sine-e1))
    return dict(first=float(sine), second=float(cost), neutral=float(ref),
                errors=[float(e1), float(e2)], interval=[float(lo), float(hi)])


def indicators(packet, n, at):
    p = (abs(packet.reshape(2, 2, n))**2).sum(axis=0)
    return np.array([1-p[:, at].sum(), p[1].sum()])


def trial(ports, q, shift, rng):
    n = len(ports.reports)
    at, = np.flatnonzero(ports.reports == 1631)
    first = ports.packet(ports.reports[0])
    second = ports.packet(1631)
    ts = np.arange(1, STOP+1)
    if shift < .025 or np.hypot(shift, ports.limit) > BOUND:
        raise ValueError("Outside the interpolation or calibrated frequency range")
    sample, y = interpolate(q, np.column_stack((first, second)), ports.limit, ts, shift, HELD,
                            work=True)
    angles, energy, field = sample[:-2], shift+sample[-2].real, sample[-1].real
    blank = neutral(q, first, ts)
    counts = angle_data(rng, angles, blank)
    estimate = infer(counts)
    lo, hi = estimate["interval"]
    if lo < .025:
        raise ValueError("Check approximation range")
    # Use only the independently reconstructed ports and the inferred interval.
    _, z = interpolate(q, second, ports.limit, [], (lo+hi)/2, HELD)
    prediction = indicators(z, n, at)
    # Use independent copies for the two questions.
    hits = draw(rng, indicators(y, n, at))
    width = HELD*(hi-lo)/2+pad()+2*ROUND
    return dict(counts=counts, motion=estimate, active=energy, field=field,
                motion_work=energy-field, through=ts,
                held=dict(predicted=prediction,
                hits=hits, width=width, error=np.abs(hits/COPIES-prediction)))
