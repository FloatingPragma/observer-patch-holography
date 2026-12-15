"""Infer a positive energy from work and admission records on a moving packet."""

from math import asin, comb, pi

import numpy as np

from .. import detector, read, spatial
from . import bank as b


def harmonics():
    """Odd sine coefficients of the through-degree-19 arcsine approximation."""
    return np.array([sum((-1)**j*comb(2*k, k)*comb(2*k+1, k-j)/(16**k*(2*k+1))
                         for k in range(j, 10)) for j in range(10)])


def work(records, divisor, baseline):
    p, e = read.frequency(records)
    if p.shape not in ((10,), (2, 3, 10)) or divisor not in (4, 8):
        raise ValueError("Missing signal or clock setting")
    f = harmonics()
    ratio, error = 2*p-1, 2*e
    if baseline is not None:
        q, dq = read.frequency(baseline)
        if q.shape != (10,):
            raise ValueError("Missing pointer reference")
        gain, dg = 2*q-1, 2*dq
        if np.any(gain <= dg):
            raise read.Unresolved("Pointer calibration does not resolve a positive gain")
        ratio = ratio/gain
        error = (error+abs(ratio)*dg)/(gain-dg)
    centre = divisor*(ratio @ f)
    error = divisor*(error @ abs(f))+2e-8
    return centre, error


def accounts(records):
    counts = records["flags"]
    if len(counts) != 3 or sum(counts) != detector.TRIALS:
        raise ValueError("Missing transfer outcomes")
    p, dp = read.frequency(np.column_stack((np.full(3, detector.TRIALS), counts)))
    costs, de = work(records["local"], 4, records.get("single"))
    total, dt = work(records["total"], 8, records.get("double"))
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
        (a, da), (c, dc) = [work(table["local"][int(side < 0), 1], 4, table.get("single"))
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


def flight(n, side, records, mass, speed, width):
    p, e = read.frequency(records["loaded"])
    q, d = read.frequency(records["blank"])
    measured = side*(p-q)
    price_err, speed_err = np.ptp(mass)/2, np.ptp(speed)/2
    delta = price_err+.85*speed_err+2e-9
    initial = 3*(3e-9+delta/.39)+3e-9
    if width is not None:
        # A compact pointer is a mixture of time translations on one bank.
        initial += (pi*.036/(4*width))**2
    allowed = initial+b.SIZE*delta
    tests = [(0, 0), (b.SIZE, side/4), (b.SIZE, -side/4)]
    expected = np.array([abs(prediction(n, b.FLIGHT, side, shift, mass, speed, t))**2
                         for t, shift in tests])
    tolerance = (e+d)+np.array([initial, allowed, allowed])[:, None, None]
    resolved = allowed < .01
    passed = (abs(expected-measured) <= tolerance) & resolved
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
                resolved=resolved,
                passed=passed, tolerance=tolerance, joint=[contrast-ea.sum(), contrast+ea.sum()],
                graded=graded, joint_allowance=2*allowed+ea.sum(),
                agrees=resolved and abs(contrast-graded) <= 2*allowed+ea.sum(),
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


def delivery(data, mass, speed):
    """Keep the one-bank work, field cost, and spin turn at 64 steps out of the fit."""
    i = int(data["side"] < 0)
    held = data["delivery"]
    first = data["prices"][0]
    z, dz = work(first["local"][i, 1], 4, first.get("single"))
    w, dw = work(held["local"][i, 1], 4, held.get("single"))
    args = [np.array([x]) for x in mass]
    _, _, a, b0 = [x.item() for x in limits(data["n"], b.PITCHES[0], *args, speed)]
    lo, hi, c, d = [x.item() for x in limits(data["n"], b.FLIGHT, *args, speed)]
    fee = [z-dz-b0-2e-7, z+dz-a+2e-7]
    span = [fee[0]+c-2e-7, fee[1]+d+2e-7]
    # Each nonzero transfer costs nine electric rungs on one uncompensated segment.
    p, e = read.frequency(data["segment"])
    shifts = [9*(x+(1-np.sqrt(x))**2) for x in (lo, hi)]
    events = data["flight"]
    turns, dt = read.frequency(events["turns"])
    x, dx = read.frequency(events["loaded"][1, 0, 0])
    expected = np.array([[1., x], [0., 0.], [0., 0.], [.5, x/2]])
    allowed = dt.copy()
    allowed[0, 1] += dx
    allowed[3, 1] += dx/2
    return dict(fee=fee, forecast=span, measured=[w-dw, w+dw],
                work_matches=read.intersects(span, (w-dw, w+dw)),
                rungs=9*p, field_prediction=shifts,
                field_matches=read.intersects((9*(p-e), 9*(p+e)),
                                              (shifts[0]-4e-6, shifts[1]+4e-6)),
                turn_hits=turns, turn_matches=bool(np.all(abs(turns-expected) <= allowed)))


def infer(records):
    n, side, prices = records["n"], records["side"], records["prices"]
    if n not in (8, 10) or side not in (1, -1) or len(prices) != 2:
        raise ValueError("Unexpected bank or preparation")
    if records["width"] not in (None, 1., 1/1024):
        raise ValueError("Unknown source calibration")
    for row in [*prices, records["half"], records["delivery"]]:
        calibrated = records["width"] is not None
        if any((row.get(key) is not None) != calibrated for key in ("single", "double")):
            raise ValueError("Mismatched pointer and calibration")
    duration = 8*2**n
    speed = np.array(spatial.ruler(records["neutral"], duration))/(duration*np.sin(pi/(4*duration)))
    bills = [accounts(row) for row in [*prices, records["half"], records["delivery"]]]
    debit = invert(prices, n, side, speed, by_work=True)
    admit = invert(prices, n, side, speed, by_work=False)
    result = dict(admission=admit, work=debit, speed=speed, accounts=bills, consistent=False)
    if not all(row["consistent"] for row in bills):
        return result
    if debit is None or admit is None or not read.intersects(debit, admit):
        return result
    mass = [max(debit[0], admit[0]), min(debit[1], admit[1])]
    result.update(price=np.array(mass)/2**n, consistent=True, delivery=delivery(records, mass, speed),
                  charge=electric(records["flight"]),
                  flight=flight(n, side, records["flight"], mass, speed, records["width"]))
    return result
