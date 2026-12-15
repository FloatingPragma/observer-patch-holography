"""Infer a positive energy from work and admission records on a moving packet."""

from math import asin, comb, pi

import numpy as np

from .. import detector, read, spatial
from . import bank as b


def harmonics():
    """Odd sine coefficients of the through-degree-19 arcsine approximation."""
    return np.array([sum((-1)**j*comb(2*k, k)*comb(2*k+1, k-j)/(16**k*(2*k+1))
                         for k in range(j, 10)) for j in range(10)])


def work(records, divisor):
    p, e = read.frequency(records)
    f = harmonics()
    centre = divisor*((2*p-1) @ f)
    error = 2*divisor*(e @ abs(f))+2e-8
    return centre, error


def accounts(records):
    counts = records["flags"]
    if len(counts) != 3 or sum(counts) != detector.TRIALS:
        raise ValueError("Missing transfer outcomes")
    p, dp = read.frequency(np.column_stack((np.full(3, detector.TRIALS), counts)))
    costs, de = work(records["local"], 4)
    total, dt = work(records["total"], 8)
    mean = costs @ p
    radius = np.sum(de @ p+(abs(costs)+de) @ dp)
    return dict(local=costs, average=mean, probabilities=p, switch=total,
                residual=total-mean.sum(), tolerance=radius+dt,
                consistent=abs(total-mean.sum()) <= radius+dt)


def limits(n, pitch, lo, hi, speed):
    """Enclose admission and forward work for every interval of candidate prices."""
    momentum = 2**n*np.linalg.norm(np.sin(b.wave(n, pitch)), axis=1)
    weights = b.ENVELOPE**2
    low = np.hypot(lo[:, None], speed[0]*momentum)
    high = np.hypot(hi[:, None], speed[1]*momentum)
    amin = .5+.5*lo*((1/np.hypot(lo[:, None], speed[1]*momentum)) @ weights)
    amax = .5+.5*hi*((1/np.hypot(hi[:, None], speed[0]*momentum)) @ weights)
    minimum = (low @ weights+lo)/(2*amax)
    maximum = (high @ weights+hi)/(2*amin)
    return amin**2, amax**2, minimum, maximum


def invert(records, n, side, speed, *, by_work):
    if by_work:
        (a, da), (c, dc) = [work(table["local"][int(side < 0), 1], 4)
                             for table in records]
        change, width = c-a, da+dc+4e-7
    else:
        rates = [read.frequency([detector.TRIALS, table["flags"][1]]) for table in records]
    lo, hi = np.array([.2]), np.array([.36])
    for _ in range(7):
        grid = np.linspace(lo[0], hi[-1], 65)
        lo, hi = grid[:-1], grid[1:]
        values = [limits(n, k, lo, hi, speed) for k in b.PITCHES]
        if by_work:
            keep = ((values[1][2]-values[0][3] <= change+width)
                    & (values[1][3]-values[0][2] >= change-width))
        else:
            keep = np.ones(len(lo), dtype=bool)
            for (p, dp), (low, high, _, _) in zip(rates, values, strict=True):
                keep &= (low <= p+dp+2e-7) & (high >= p-dp-2e-7)
        if not keep.any():
            return None
        lo, hi = lo[keep], hi[keep]
    return lo[0], hi[-1]


def prediction(n, pitch, side, offset, mass, speed, elapsed, standing=False):
    """Two-parity prediction from inferred scalar and neutral travel, without a spectrum."""
    x = np.mean(mass)
    motion = np.mean(speed)*2**n*np.sin(b.wave(n, pitch))
    energy = np.hypot(x, np.linalg.norm(motion, axis=1))
    # On a symmetric receiving aperture both transverse terms integrate to zero.
    a = .5*(1+x/energy)
    z = motion[:, 2]/(2*energy)
    vector = b.ENVELOPE*b.collector(n, pitch, standing)
    phase = 2*pi*offset*(pitch+b.OFFSETS[:, 2])-side*elapsed*energy
    total = vector*np.exp(1j*phase)/np.sqrt(2*np.dot(b.ENVELOPE**2, a))
    u, v = total @ a, -1j*(total @ z)
    plus = np.array([u, v, ((1-1j)*u+(1+1j)*v)/2])
    minus = np.array([u, -v, ((1-1j)*u-(1+1j)*v)/2])
    return np.stack((plus, minus))


def flight(n, side, records, mass, speed):
    p, e = read.frequency(records["loaded"])
    q, d = read.frequency(records["blank"])
    measured = side*(p-q)
    price_err, speed_err = np.ptp(mass)/2, np.ptp(speed)/2
    delta = price_err+.85*speed_err+2e-9
    initial = 3*(3e-9+delta/.39)+3e-9
    allowed = initial+b.SIZE*delta
    tests = [(0, 0), (b.SIZE, side/4), (b.SIZE, -side/4)]
    expected = np.array([abs(prediction(n, b.FLIGHT, side, shift, mass, speed, t))**2
                         for t, shift in tests])
    tolerance = (e+d)+np.array([initial, allowed, allowed])[:, None, None]
    passed = abs(expected-measured) <= tolerance
    captured = np.sum(measured[:, :, :2], axis=(1, 2))
    bound = np.sum((e+d)[:, :, :2], axis=(1, 2))
    a, ea = read.frequency(records["joint"])
    contrast = a[1, 1]+a[0, 0]-a[1, 0]-a[0, 1]
    amplitudes = np.column_stack([prediction(n, k, side, side*np.sign(k)/4, mass,
                                              speed, b.SIZE, True)[0, :2]
                                  for k in (b.FLIGHT, -b.FLIGHT)])
    graded = abs(np.linalg.det(amplitudes))**2
    hits, dh = read.frequency(records["singles"])
    idle, di = read.frequency(records["idle"])
    singles, err = side*(hits-idle), dh+di
    if np.min(singles-err) <= 0:
        raise read.Unresolved("No resolved independent arrivals")
    product = [m[0, 0]*m[1, 1]+m[0, 1]*m[1, 0] for m in (singles-err, singles+err)]
    return dict(captured=captured, capture_error=bound, observed=measured, predicted=expected,
                passed=passed, tolerance=tolerance, joint=[contrast-ea.sum(), contrast+ea.sum()],
                graded=graded, joint_allowance=2*allowed+ea.sum(),
                agrees=abs(contrast-graded) <= 2*allowed+ea.sum(),
                product=product, excludes_product=contrast-ea.sum() > product[1])


def electric(records):
    p, e = read.frequency(records["loaded"][1, 0, 0])
    q, f = read.frequency(records["blank"][1, 0, 0])
    v, dv = read.frequency(records["cut"])
    y, dy = 2*(v[1]-v[0]), 2*dv.sum(axis=0)
    if abs(p-q) <= e+f:
        raise read.Unresolved("Charge comparison needs an arrival")
    ratios = np.array([(y+j*dy)/(p-q+i*(e+f)) for i in (-1, 1) for j in (-1, 1)])
    if np.max(abs(ratios)) >= 1:
        raise read.Unresolved("Electric cut unresolved")
    lo, hi = ratios.min(axis=0), ratios.max(axis=0)
    charges = [27*(asin(lo[0])-asin(hi[1])), 27*(asin(hi[0])-asin(lo[1]))]
    return sorted(np.sign(p-q)*np.array(charges))


def infer(records):
    n, side, prices = records["n"], records["side"], records["prices"]
    duration = 8*2**n
    speed = np.array(spatial.ruler(records["neutral"], duration))/(duration*np.sin(pi/(4*duration)))
    bills = [accounts(row) for row in [*prices, records["half"]]]
    debit = invert(prices, n, side, speed, by_work=True)
    admit = invert(prices, n, side, speed, by_work=False)
    result = dict(admission=admit, work=debit, speed=speed, accounts=bills, consistent=False)
    if debit is None or admit is None or not read.intersects(debit, admit):
        return result
    mass = [max(debit[0], admit[0]), min(debit[1], admit[1])]
    result.update(price=np.array(mass)/2**n, consistent=True,
                  charge=electric(records["flight"]),
                  flight=flight(n, side, records["flight"], mass, speed))
    return result
