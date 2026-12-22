"""Receiver banks, simultaneous finite-count intervals, and common-unit forecasts."""
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser.__main__ import overlap_records
from model.experiments.mamenas_visser.defect_field import EDGE, rest_gate
from ...clock_readout import angle_read, material_hand, signed_error
from ...row_02.acquisition import histogram, mode_frame, projector
from .routing import evolve

SHOTS = 2**38
FAMILY = 10000
ERROR = signed_error(SHOTS, FAMILY)
STOPS = (1, 2, 4)
AXES = {"X": 1, "Y": -1j}


def counts(rng, p):
    return histogram(rng, p, SHOTS)["draws"]


def restriction(contrast):
    axial, circular = mode_frame(EDGE, 0, contrast)
    circulars = np.column_stack((circular.conj(), circular))
    rails = circulars @ (np.array([[1., 1.], [1., -1.]]) / np.sqrt(2))
    op, other = law.seam_kraus(EDGE, contrast)
    coin = rails.conj().T @ op @ rails
    if (np.linalg.norm(op @ axial - axial) + np.linalg.norm(op @ rails - rails @ coin)
            + np.linalg.norm(other @ rails)) > 1e-11:
        raise ValueError("physical rest turn fails closure on the registered rays")
    return axial, rails, coin


def booking(rng, n):
    nominal, _ = rest_gate(n)
    a, b = np.eye(6)[:2]
    stock = np.sqrt(1 - nominal**2 / 2) * a + nominal / np.sqrt(2) * b
    rec = overlap_records(projector(a), projector(stock), rng, 2**36)
    return rec, np.sqrt(rec["phi_estimate"])


def hand(rng, s, sector, n):
    points = (1, n // 2)
    banks = [material_hand(EDGE, sector, s, t, rng, SHOTS) for t in points]
    a, b = [angle_read(record, FAMILY) for record in banks]
    t = points[-1]
    lo = math.ceil((t*a[0] - b[1]) / math.tau)
    hi = math.floor((t*a[1] - b[0]) / math.tau)
    if lo != hi:
        raise ValueError("independent Ramsey hand failed to resolve its turn count")
    interval = [max(a[0], (b[0] + lo*math.tau)/t), min(a[1], (b[1] + lo*math.tau)/t)]
    if not 0 < interval[0] < interval[1]:
        raise ValueError("inconsistent hand stops")
    return {"visits": points, "banks": banks, "per_visit": interval}


def ramp(n, winding, direction):
    wave = np.zeros((n, 2), complex)
    wave[:, direction] = np.exp(1j*math.tau*winding*np.arange(n)/n) / math.sqrt(n)
    return wave


def spatial(rng, source):
    # Interferometer compares neighbors on the registered cyclic order.
    z = np.vdot(source, np.concatenate((source[1:], source[:1])))
    banks = {key: histogram(rng, [(1+(phase*z).real)/2, (1-(phase*z).real)/2], SHOTS)
             for key, phase in AXES.items()}
    return {"quadratures": banks, "q": angle_read(banks, FAMILY)}


def wire_probability(guide):
    return (1 - 2**-20)**guide["primitives"]


def losses(w, t, vacuum=.5, matter=.5):
    out = np.zeros(5)
    for _ in range(t):
        out += [matter/2, matter/4, (vacuum+matter/4)*(1-w), w*matter/8, w*matter/16]
        vacuum *= w
        matter *= w/16
    return list(out), vacuum, matter


def signed_interval(record):
    z = (record[0]-record[1])/sum(record)
    return [z-ERROR, z+ERROR]


def ratio(a, b):
    if b[0] <= 0:
        raise ValueError("denominator calibration has no positive lower bound")
    values = [x/y for x in a for y in b]
    return [min(values), max(values)]


def stop(rng, source, coin, guide, t, *, transport=True, sites_read=False):
    actual = source.copy()
    for _ in range(t):
        actual = evolve(actual, coin, guide, transport=transport)
    w = wire_probability(guide)
    loss, v, m = losses(w, t)
    z = np.vdot(source, actual)
    # Mark and vacuum pass the same tag tape in each Ramsey arm. An in-flight
    # address read distinguishes all marked branches from the blank.
    survival = w**t
    data = {}
    for axis, phase in AXES.items():
        if sites_read:
            # The position read is immediately before terminal recombination;
            # keep the full mixture of its marked conditional polarization rays.
            resolved = np.einsum("ij,ij->i", source.conj(), actual)
            aligned = float(np.vdot(resolved, resolved).real)
            signed = 0.
        else:
            aligned = float(abs(z)**2)
            signed = (phase*z).real
        plus = survival*(1+aligned+2*signed)/4
        minus = survival*(1+aligned-2*signed)/4
        off = max(0., v+m-plus-minus)
        data[axis] = counts(rng, [plus, minus, off, *loss])
    return data


def transfer_gain(rng, guide):
    n = len(guide["A"])
    source = ramp(n, 0, 0)
    return {t: stop(rng, source, np.eye(2), guide, t)["X"] for t in STOPS}


def local_pulse(rng, guide):
    n = len(guide["A"])
    w = wire_probability(guide)
    loss, _, _ = losses(w, 1, 0, 1)
    records, intervals = {}, []
    for direction in (0, 1):
        packet = np.zeros((n, 2), complex)
        packet[0, direction] = 1.
        returned = evolve(packet, np.eye(2), guide)
        p = w * np.sum(abs(returned)**2, axis=1)
        c = counts(rng, [*p, *loss])
        qualified = sum(c[:n])
        destination = 1 if direction == 0 else n-1
        if qualified == 0 or c[destination] != qualified:
            raise ValueError("pulse failed its independent zero-turn displacement control")
        tail = -math.expm1(math.log(.01/FAMILY)/qualified)
        records[str(direction)] = {"position_then_losses": c, "qualified": qualified}
        intervals.append((1-n*tail, 1+n*tail))
    return {"counts": records, "links_per_visit": [max(x[0] for x in intervals),
                                                  min(x[1] for x in intervals)]}


def frequency(series, calibration):
    allowed = [(0., math.pi)]
    for t in STOPS:
        ranges = [signed_interval(arm[t]["X"]) for arm in series]
        raw = [sum(x[i] for x in ranges)/len(ranges) for i in (0, 1)]
        lo, hi = ratio(raw, signed_interval(calibration[t]))
        if hi < -1 or lo > 1:
            return []
        amin, amax = math.acos(min(1., hi)), math.acos(max(-1., lo))
        bands = [(l, u) for j in range(-t, t+1) for sign in (-1, 1)
                 for l, u in [(min(sign*amin, sign*amax)/t + math.tau*j/t,
                               max(sign*amin, sign*amax)/t + math.tau*j/t)]]
        allowed = [(max(a, l), min(b, u)) for a, b in allowed for l, u in bands
                   if max(a, l) <= min(b, u)]
    # Coincident winding branches share endpoints at principal extrema.
    if not allowed:
        return []
    merged = []
    for l, u in sorted(allowed):
        if merged and l <= merged[-1][1] + 1e-14:
            merged[-1][1] = max(merged[-1][1], u)
        else:
            merged.append([l, u])
    return merged


def quadratures(rng, n, winding, coin, guide, calibration, **reader):
    source = [ramp(n, winding, a) for a in range(2)]
    data = [{t: stop(rng, p, coin, guide, t, **reader) for t in STOPS} for p in source]
    return {"by_polarization": data, "principal_phase": frequency(data, calibration)}


def fringe(rng, coin, guide):
    n = len(guide["A"])
    w = wire_probability(guide)
    loss, _, m = losses(w, 1, 0, 1)
    x = np.zeros((n, 2), complex)
    y = np.zeros_like(x)
    x[0, 0], y[2, 1] = 1, 1
    out_x, out_y = (evolve(p, coin, guide) for p in (x, y))
    detector = np.array([1, 1]) / np.sqrt(2)
    amplitudes = [np.vdot(detector, p[1]) for p in (out_x, out_y)]
    probabilities = [w*abs((amplitudes[0]+sign*amplitudes[1])/np.sqrt(2))**2 for sign in (1,-1)]
    probabilities.append(w*sum(abs(a)**2 for a in amplitudes)/2)
    return {k: counts(rng, [p, m-p, *loss])
            for k, p in zip(("coherent_plus", "coherent_minus", "path_read"), probabilities)}


def absolute(a):
    return [0 if a[0] <= 0 <= a[1] else min(map(abs,a)), max(map(abs,a))]


def intersects(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def forecast(q, rest, duration, pulse, n, phase):
    q = absolute(q)
    bound = lambda g,x: math.acos(max(-1.,min(1.,math.cos(g)*math.cos(x))))
    # cos(q) can cross zero on the high-winding monitor.
    corner = [bound(g,x) for g in rest for x in q]
    exact = [min(corner), max(corner)]
    a, b = rest[1], q[1]
    r = math.hypot(a,b)
    if a+b >= math.pi:
        raise ValueError("outside the declared principal-angle bound")
    rem = a*a*b*b*r/(3*math.sin(r))/duration[0]**2 if r else 0.
    # The stronger constant is for a ONE-turn rather than two-turn product.
    m = ratio(rest, duration)
    c = ratio([x/n for x in pulse], duration)
    k = [x*n for x in q]
    ordinary = [m[i]**2 + (c[i]*k[i])**2 for i in (0,1)]
    parabola = [m[0] + (c[0]*k[0])**2/(2*m[1]), m[1] + (c[1]*k[1])**2/(2*m[0])]
    if len(phase) != 1:
        raise ValueError("coherent temporal response did not select one frequency")
    omega = ratio(phase[0], duration)
    observed_omega2 = [x*x for x in omega]
    error = [observed_omega2[0]-ordinary[1], observed_omega2[1]-ordinary[0]]
    speed_extra = k[1]**2 / (n*duration[0])**2 * max(abs(v*v-1) for v in pulse)
    return {"observed_phase": phase[0], "predicted_phase": exact,
            "matches_finite": intersects(phase[0], exact), "frequency": omega, "mass": m,
            "measured_c": c, "measured_k": k, "ordinary_omega2_forecast": ordinary,
            "observed_omega2": observed_omega2, "ordinary_residual": error,
            "finite_upper_bound_omega2": rem, "speed_calibration_allowance": speed_extra,
            "matches_bounded_ordinary": intersects(error, [-rem-speed_extra,speed_extra]),
            "matches_exact_ordinary": intersects(observed_omega2, ordinary),
            "matches_parabola": intersects(omega, parabola)}
