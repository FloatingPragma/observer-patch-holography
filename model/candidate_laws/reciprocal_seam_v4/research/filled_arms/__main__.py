"""Print the binary detector banks, calibrated comparisons and controls as JSON."""

import json

import numpy as np

from . import compare, meter, reservoir
from .arms import Arms


def replay():
    s = Arms()
    rates = compare.moving(s)
    fit = meter.infer(rates)
    angles = meter.angles(fit)
    reference = compare.fill(s, angles)
    off = {}
    for key, setting in (("pooled", dict(shared=True)), ("symmetric", dict(graded=False)),
                         ("open_ends", dict(ends=False))):
        other = Arms(**setting)
        off[key] = abs(np.vdot(reference, other.wait(reference, 3)))**2

    clocks = []
    rng = np.random.default_rng(311)
    for f in (-3, -2, -1, 0):
        pair = Arms(centre=f)
        state = compare.together(pair)
        raw = compare.clock(pair, state, 57)
        phases = meter.phase(raw)
        clocks.append(dict(field=f, reports=raw.tolist(),
                           fringes=[[z.real, z.imag] for z in phases],
                           store_rates=reservoir.calibrate(f),
                           single_move=reservoir.pulse(pair, angles, -2, 64)))
        if f == -1:
            hits = {t: rng.binomial(100000, compare.clock(pair, state, t))
                    for t in (1, 4, 16, 64, 256)}
            sampled = dict(hits={t: x.tolist() for t, x in hits.items()},
                           gap=meter.sampled_clock(hits, 100000))

    ends = []
    for arm in (0, 1):
        turn = np.array([compare.recoil(s, angles, k, arm, (0, 1, 7, 23)) for k in (1, 2)])
        ends.append(dict(arm=arm, rates=turn.tolist(), gap=meter.recoil_gap(turn[:, :2])))
    fixed = []
    for k in (1, 2):
        plus = [reservoir.balanced(s, angles, f, 64, k) for f in (-3, -2, -1, 0)]
        minus = reservoir.balanced(s, angles, -2, 64, k, sign=-1)
        reverse = reservoir.balanced(s, angles, -2, 64, k, reverse=True)
        fixed.append(dict(line=k, plus=plus, minus=minus, reverse=reverse,
                          unconditional=(plus[1]["joint"] + minus["joint"])/2))

    return dict(moving=rates.tolist(), predicted=fit, centre=clocks, sampled=sampled,
                ends=ends, fixed_load=fixed, controls=off, electron_mass=None)


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, allow_nan=False))
