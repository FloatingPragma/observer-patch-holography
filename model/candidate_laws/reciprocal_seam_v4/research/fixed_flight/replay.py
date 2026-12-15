"""Check the frozen wave and single-bank forecasts. Retain the blank counts."""

from math import pi

import numpy as np

from ..active_recoil import compensation
from ..pair_guide import plan as meter_plan
from ..port_motion import ports
from . import circuit, plan, reader, training


def waves(side, guide, y, fit, *, phase=0.):
    rng = np.random.default_rng(plan.RESERVE+side)
    trials = []
    for mode in plan.MODES:
        v, clicks = circuit.launch(mode, rng)
        q = reader.pitch(clicks)
        for t in plan.STOPS:
            chord = reader.predict(fit, clicks, t)
            linear = reader.predict(fit, clicks, t, linear=True)
            data = guide.terminal(t, y, v, q, rng, phase=phase)
            value = reader.excess(data)
            trials.append(dict(mode=mode, launch=clicks, t=t, chord=chord, linear=linear,
                               terminal=data, excess=value.tolist()))
    return trials


def local(side, guide, y, step):
    rng = np.random.default_rng(plan.PACKET+side)
    tag = np.eye(len(step))[:, 0]
    charged, neutral = [], []
    for t in plan.FLIGHT:
        hits = guide.localized(t, y, rng)
        blank, loaded = reader.rates(hits, (2, 2*plan.SIZE))
        charged.append(dict(t=t, counts=hits, centre=(24*(loaded-blank)).tolist(),
                            radius=plan.RADIUS))
        tag = step @ tag
        k = rng.multinomial(plan.TRIALS, abs(tag)**2)
        neutral.append(dict(t=t, counts=k.tolist(), centre=(k/plan.TRIALS).tolist(),
                            radius=plan.ERROR))
    return dict(charged=charged, neutral=neutral, arrival=reader.arrivals(charged),
                colour_arrival=reader.arrivals(neutral))


def deviation(rows, model):
    return max(float(max(abs(np.subtract(r["excess"], r[model]["centre"])))
                     -r[model]["radius"]) for r in rows)


def run():
    step = circuit.tag_step()
    rows = []
    for side, y, flags in training.source():
        h = circuit.route(side)
        guide = circuit.Release(h)
        initial = training.train(side, y, step, guide)
        control = training.train(side, y, step, guide, phase=pi/12)
        trials = waves(side, guide, y, initial["fit"])
        changed = waves(side, guide, y, control["fit"], phase=pi/12)
        flight = local(side, guide, y, step)
        # Work is read only after the motion forecasts.
        links = ports.links(3 if side else -3)
        bill = compensation.meter(links, y, 1, np.random.default_rng(1571+side),
                                  meter_plan.calibrate())
        rows.append(dict(side=side, source=flags, training=initial, waves=trials, flight=flight,
                         misaligned=dict(training=control, waves=changed), donor=bill))
    return dict(drop=plan.DROP, size=plan.SIZE, trials=plan.TRIALS, rows=rows)
