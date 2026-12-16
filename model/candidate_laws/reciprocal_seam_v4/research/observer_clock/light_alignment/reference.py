"""Predict stationary receiver prices from charged and exchange-symmetric pulses."""

import json
from math import pi, sqrt

import numpy as np
from mpmath.ctx_iv import MPIntervalContext
from scipy.linalg import expm

from . import supplier as bank, transfer as t

PITCHES = (.04, -.04, .073, .125, .36, .8)
FIELDS = ((-1, 1.), (0, 1.), (-2, 1.), (1, 1.), (-1, .75))


def port(guide, visit, rho, marked=False):
    """Stop failures at this visit. Keep unnormalized output on each flag."""
    h = guide.generator(visit)
    u = expm(-1j*h)
    perm = np.arange(10)
    for edge in guide.sector.layers[visit]:
        perm = perm[guide.sector.swaps[edge]]
    opposite = u[np.ix_(perm, perm)]
    plain = u @ rho @ u.conj().T
    reversed_pair = opposite @ rho @ opposite.conj().T
    cross = u @ rho @ opposite.conj().T
    together = (plain+reversed_pair)/4
    fringe = 0 if marked else (cross+cross.conj().T)/4
    # Mean controller work on the two controlled exchanges, including failures.
    middle = rho[np.ix_(perm, perm)]
    flipped = u @ middle @ u.conj().T
    before = np.trace(h @ (middle-rho)).real/2
    after = np.trace(h @ (reversed_pair-flipped)).real/2
    return together+fringe, together-fringe, [float(before), float(after)]


def probe(guide, k, marked=False):
    """Calibrate on a sharp copy and read the transmitting reference separately."""
    sharp = np.zeros((10, 10))
    sharp[guide.ix[4], guide.ix[4]] = 1.
    received, _, _ = port(guide, 0, sharp, marked)
    success = float(np.trace(received).real)
    p = float(received[guide.ix[5], guide.ix[5]].real)/success
    a = np.array([[sqrt(1-p), 1j*sqrt(p)], [1j*sqrt(p), sqrt(1-p)]])
    phase = np.diag([1., -np.exp(-1j*k)])
    z, v = np.linalg.eig(phase.conj().T @ a @ phase @ a)
    x = np.zeros(10, complex)
    x[guide.ix] = np.kron(np.exp(1j*(pi+k)*np.arange(-2, 3)),
                          v[:, z.imag.argmin()])/sqrt(5)
    y, lost_a, work_a = port(guide, 0, np.outer(x, x.conj()), marked)
    last, lost_b, work_b = port(guide, 1, y, marked)
    probabilities = [float(np.trace(r).real) for r in (lost_a, lost_b, last)]
    cuts = [[float(y[j, j].real), float(last[j, j].real)]
            for j in guide.ix[[4, 6]]]
    return dict(success=success, transfer=p, flags=probabilities,
                exchange_work=[work_a, work_b], cuts=cuts)


def comparison(guide, k):
    """Collect raw store contrasts and current records before inference."""
    plus, minus = [bank.series(guide, k, sign)[1] for sign in (1, -1)]
    gap = float(np.diff(guide.meter()[0])[0])
    rows = []
    for i, j in enumerate(t.HOMES):
        rows.append(dict(pair=t.waves.PATH[2*j:2*j+2], gap=gap,
                         positive=float(plus["stores"][j, 1]),
                         negative=float(minus["stores"][j, 1]),
                         cut=plus["cuts"][i, :, 1].tolist()))
    return rows


def uncertainty(row, probe_row, receiver, eps=t.waves.EPS):
    """Enclose meter extrapolation and nonlinear divisions at fixed launches."""
    iv = MPIntervalContext()
    iv.dps = 35

    def bound(x, amplification=1):
        radius = iv.mpf(eps)*amplification+iv.mpf("1e-13")
        return iv.mpf(x)+iv.mpf([-1, 1])*radius

    # L1 gains of the two linear reconstructions with overlap 3/4.
    cuts = [bound(x, iv.mpf(25)/9) for x in row["cut"]]
    v = (cuts[1]-cuts[0])*5/2
    qplus = bound(row["positive"], iv.mpf(115)/27)
    qminus = bound(row["negative"], iv.mpf(115)/27)
    gap = bound(row["gap"])
    s = bound(probe_row["success"])
    before, after = map(bound, probe_row["cuts"][receiver])
    if s.a <= 0:
        raise ValueError("Unresolved sum port")
    u = (after/s**2-before/s)*5/2
    if u.a <= 0 <= u.b:
        raise ValueError("Unresolved reference current")
    factor = 1-v**2/(s*u**2)
    if factor.a <= 0:
        raise ValueError("Unresolved difference of speeds")
    projection = iv.sqrt(factor)
    return dict(estimate=projection*5*gap*(qplus-qminus)/2,
                gamma=1/projection, price=5*gap*qplus)


def bounds(value):
    return [float(value.a)-1e-12, float(value.b)+1e-12]


def predict(row, pulse, j, neutral_speed):
    s = pulse["success"]
    a, b = pulse["cuts"][j]
    u = 2.5*(b/s**2-a/s)
    v = 2.5*(row["cut"][1]-row["cut"][0])
    moving = 2.5*row["gap"]*(row["positive"]-row["negative"])

    def infer(speed2):
        return moving*sqrt(1-v*v/speed2) if speed2 > v*v else None

    return dict(current=v, reference=u, excess=moving, stationary=infer(s*u*u),
                unweighted=infer(u*u), neutral=infer(neutral_speed**2))


def fit(low, high):
    """Infer an unknown additive origin using the positive branch alone."""
    change = high["gamma"]-low["gamma"]
    if change.a <= 0:
        raise ValueError("Insufficient motion contrast")
    excess = (high["price"]-low["price"])/change
    offset = low["price"]-low["gamma"]*excess
    return dict(contrast=bounds(excess), offset=bounds(offset),
                stationary_deposit=bounds(low["price"]+(1-low["gamma"])*excess))


def experiment(links, field, gain):
    guide = t.build(links, field, gain)
    neutral = t.neutral(t.build(links, None, gain))
    speeds = [2.5*(cut[1][1]-cut[0][1]) for cut in neutral]
    runs = []
    selected = {}
    for k in PITCHES:
        pulse, spoiled = (probe(guide, k, marked) for marked in (False, True))
        rows = comparison(guide, k)
        answers = []
        intervals = []
        for j, row in enumerate(rows):
            answer = predict(row, pulse, j, speeds[j])
            marked = predict(row, spoiled, j, speeds[j])
            interval = uncertainty(row, pulse, j)
            answers.append(dict(**answer, marked=marked["stationary"],
                                interval=bounds(interval["estimate"])))
            intervals.append(interval)
        if k in (.04, .125):
            selected[k] = intervals
        runs.append(dict(pitch=k, pulse=pulse, spoiled=spoiled, records=rows, answers=answers))
    one_branch = [fit(lo, hi) for lo, hi in zip(selected[.04], selected[.125], strict=True)]
    return dict(field=field, gain=gain, runs=runs, one_branch=one_branch,
                stationary=comparison(guide, 0.))


def run():
    links = t.waves.wiring(False)
    return dict(manifest_sha256=t.waves.step.PIN, holders=t.waves.PATH,
                cases=[experiment(links, f, gain) for f, gain in FIELDS])


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
