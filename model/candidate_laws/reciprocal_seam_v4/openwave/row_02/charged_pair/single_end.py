"""Two exchange signs per copy compare one charged end with its own wait."""

from math import asin, pi

import numpy as np

from ...row_23.scale_probe import phasors
from . import gap
from .meter import EPS, bounds, iv, probability

LAG = 512
OFFSETS = (0, 1, LAG)
REPEATS = 10
ENDS = ("receiver", "donor")


def signs(unit, swap, prices=0.):
    """Last sign requires a lower and vacancy at the join. Keep both first answers."""
    v = np.zeros((65, 2), complex)
    v[0] = .5
    v[1] = [.5, -.5]
    v = v[swap]
    # The unreturned changed words here have identical central labels:
    # at most one end is live. The terminal pair test misses those words.
    banks = []
    step = np.exp(-1j*np.broadcast_to(prices, (65,)))[:, None]*unit
    slow = np.linalg.matrix_power(step, LAG)
    for start in (v, slow @ v):
        rows = []
        w = start
        for _ in range(3*REPEATS+2):
            a, b = w[swap[:2]]
            rows.append([[abs(a+s*z*b)**2/2 for s in (1, -1)] for z in (1, -1j)])
            w = step @ w
        banks.append(np.asarray(rows))
    return np.stack((banks[0][:-1], banks[0][1:], banks[1][:-1]))


def paired(active, idle):
    """Two signed product questions on independent copies with a shared delay."""
    def complex_scores(banks):
        return np.array([phasors(row[:, None])[:, 0] for row in banks])

    weights = np.ones(1)
    for _ in range(REPEATS):
        weights = np.convolve(weights, np.full(4, .25))
    z = (complex_scores(active)*complex_scores(idle).conj()) @ weights
    rates = .5+np.column_stack((z.real, z.imag))/4
    return rates.round(11).tolist()


def line(rates, *, joint=False):
    """Lift the one- or two-receiver signed clock on the calibrated short branch."""
    if np.shape(rates) != (3, 2):
        raise ValueError("Expected three matched delays")
    for p in np.ravel(rates):
        probability(p)
    scale, contrast, spread = (16, .12, 5e-8) if joint else (4, .42, 2e-8)
    a, b, c = (np.array(rates)-.5) @ np.array([scale, scale*1j])
    if min(abs(a), abs(b), abs(c)) < contrast or np.ptp(np.abs([a, b, c])) > spread:
        raise ValueError("Unresolved return line")
    coarse = np.angle(b/a)
    fine = np.angle(c/a)
    turns = round((LAG*coarse-fine)/(2*pi))
    value = (fine+2*pi*turns)/LAG
    error = (23 if joint else 6)*EPS+1e-12
    radius = (asin(error/abs(a))+asin(error/abs(c))+1e-11)/LAG
    if abs(coarse-value) > asin(error/abs(a))+asin(error/abs(b))+radius+1e-11:
        raise ValueError("Unmatched return delay")
    return iv.mpf(value)+iv.mpf([-radius, radius])


def infer(a, b):
    """One arm alone, without a supplied rate, field, or pair reading."""
    h, d = (a+b)/2, (b-a)/2
    if h.a <= 0 or abs(d).a <= h.b:
        raise ValueError("No resolved positive exchange rate")
    g = (d**2-h**2)/(2*h)
    w = g+h
    if not (.78 < g.a and w.b < .79):
        raise ValueError("Outside calibrated rotation window")
    inertia = iv.sin(2*w)*(w/(g*iv.sin(w)))**2
    return dict(mean=bounds(h), slope=bounds(d), gain=bounds(g), inertia=bounds(inertia))


def panel(f, b, shift=0.):
    idle = gap.matching(f, b, active=())
    # Optional price on all transferred words, even when held.
    prices = np.r_[0., np.full(64, shift)]
    rows = {}
    for receiver in (True, False):
        turns = range(8, 15, 2) if receiver else range(0, 7, 2)
        unit = gap.matching(f, b, active=turns)
        placements = []
        for i in range(8):
            swap = gap.route(0, i) if receiver else gap.route(i, 0)
            live = signs(unit, swap, prices)
            wait = signs(idle, swap, prices)
            placements.append(paired(live, wait))
        assert np.max(abs(np.subtract(placements, placements[:2]*4))) < 3e-11
        inner, outer = map(line, placements[:2])
        rows["receiver" if receiver else "donor"] = dict(
            matched=placements[:2], inner=bounds(inner), outer=bounds(outer),
            **infer(inner, outer))
    return rows


def read(mounted=False):
    links = gap.m.waves.wiring(mounted)
    rows = []
    for f in gap.FIELDS:
        b = -3-f
        base = gap.m.preparation(f, b)[1][0]
        strict = gap.m.supply(links, gap.m.exterior(links, base))
        ends = panel(f, b)
        total = sum(iv.mpf(ends[k]["mean"]) for k in ENDS)
        rows.append(dict(field=f, strict=strict, ends=ends, predicted_joint=bounds(total)))
    return dict(release=gap.m.step.s.RELEASE, manifest_sha256=gap.m.step.PIN,
                archive_sha256=gap.m.step.DIGEST, level=4, seed=gap.m.step.s.SEED,
                holders=list(gap.m.PATH), resolution=EPS, delay_sums=REPEATS,
                stops=list(OFFSETS), panels=rows, electron_rest_energy=None)


if __name__ == "__main__":
    gap.cli(read, __file__)
