"""Expose the signed cubic guide on both arms of the compensated emission."""

import numpy as np

from ..fixed_flight import training
from . import audit, exposure, forecast, graph, readout, terminal
from .instruments import STOPS, TRIALS, WAVES, binomial, multinomial

SEED = 1637


def observe(w, t, rng):
    return dict(fringe=binomial(rng, (1-w.fringe(t).imag)/2),
                odd=[binomial(rng, p) for p in w.odd],
                filter=multinomial(rng, -np.diff(w.keep)),
                rejects=w.rejected(), work=float(w.work), success=float(w.keep[-1]))


def record(side, y, calibration, rng, reverse):
    twist = graph.rim(3 if side else -3).prod()
    waves = [exposure.Exposure(graph.lanes(side, k, reverse=reverse), y, twist)
             for k in range(graph.SIZE)]
    counters = [observe(waves[k], t, rng) for k, t in WAVES]
    local = [multinomial(rng, exposure.local(waves, t)) for t in STOPS]
    return dict(bridge_reversed=reverse, waves=counters, arrivals=local,
                terminal=None if reverse else terminal.report(side, waves),
                filter_mean=np.mean([w.keep for w in waves], axis=0).tolist(),
                report=readout.compare(calibration, counters, local))


def run():
    rng = np.random.default_rng(SEED)
    tags = np.random.default_rng(forecast.SEED)
    rows = []
    for side, y, flags in training.source():
        raw = forecast.calibration(tags, y)
        cases = [record(side, y, raw, rng, reverse) for reverse in (False, True)]
        priority = audit.schedules(side, np.eye(24)[0])
        rows.append(dict(side=side, preparation=flags, calibration=raw, cases=cases,
                         one_port_schedule=priority))
    return dict(trials=TRIALS, source_drop=18, park=exposure.PARK, seed=SEED,
                calibration_seed=forecast.SEED, singles=list(audit.charged_singles()), rows=rows)
