"""Transfer and return a lower with a persistent electric step at the gate."""

import json

import numpy as np

from ..... import survey
from .....bulk import repeat
from .. import crossing
from . import bath, experiment, load, read

RIMS = ("fixed", "omit", "double", "collar")
SETTINGS = (("add", 23, 4), ("hole", 23, 4), ("pair", 11, 3), ("pair", 11, 4))


def compare(home, rest, rates, records, sources, index):
    rng = np.random.default_rng([2026120202, home, 37, index])
    hits = rng.binomial(read.TRIALS, [rates["AB"], *rates["AC"]])
    price = load.calibration(hits)

    def trial(key, t, n):
        source = sources[key]
        cost = rest*(2 if key == "pair" else 1)
        ledger = [bath.analyser(source.field, cost, t, n, p, source.static) for p in (1, -1j)]
        seen = rng.binomial(read.TRIALS, [a["probability"] for a in ledger])
        shift = load.correction(records[key], key, n, price)
        return seen, ledger, shift

    first = {}
    for key in ("add", "hole"):
        seen, ledger, shift = trial(key, 4, 1)
        first[key] = dict(hits=seen, work=ledger, **read.infer(seen, shift))
    tests = []
    for key, t, n in SETTINGS:
        seen, ledger, shift = trial(key, t, n)
        pred, pad = read.forecast(first, key, t, shift)
        theta, uncertainty, contrast = read.read(seen)
        tests.append(dict(load=key, counts=t, writes=n, predicted=pred, hits=seen,
                          observed=theta, error=abs(read.wrap(theta-pred)), allowance=pad+uncertainty,
                          visibility=contrast, work=ledger))
    return dict(calibration=hits, price=price, first=first, tests=tests)


def run():
    data = survey.recover()
    chart, gates, calibration, digest = read.apparatus()
    records = {key: load.history(chart, gates, key) for key in read.LOAD}
    if calibration["manifest"] != survey.screen_inputs.MANIFEST:
        raise ValueError("Check common calibration run")
    rest = {home: np.linalg.norm(crossing.emulator(repeat.recover(data, i == 0)[0]))
            for i, home in enumerate(data.homes)}
    models = {}
    for index, name in enumerate(RIMS):
        sources = load.solve(chart, gates, name)
        costs = {key: source.works() for key, source in sources.items()}
        homes = {h: compare(h, r, calibration["BC_rates"], records, sources, index)
                 for h, r in rest.items()}
        models[name] = dict(costs=costs, homes=homes)
    return dict(manifest=calibration["manifest"], extract=survey.screen_inputs.EXTRACT,
                contacts=survey.screen_patch.PIN, flux_sha256=digest, gates=gates,
                trials=read.TRIALS, records=records, models=models)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=experiment.encode))
