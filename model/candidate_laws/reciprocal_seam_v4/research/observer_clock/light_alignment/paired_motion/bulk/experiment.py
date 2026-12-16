"""Run both local decoders, field settings, clock comparisons and angular pulses."""

import json

import numpy as np

from .. import survey
from . import clock, electric, exchange, repeat, spin


def run():
    data = survey.recover()
    homes = {}
    for optical, address in zip((True, False), data.homes):
        pattern, census = repeat.recover(data, optical)
        homes[address] = dict(census=census, axes=[repeat.axes(data, optical, m) for m in (3, 1)],
                              junction=exchange.rail(pattern), trials=[])
        for length in (2048, 4096):
            for stream, capacity in enumerate((3, 1)):
                field, *pairs = electric.survey(length, pattern.cost, capacity)
                local = clock.local_meter(pattern.cost, length, address, pairs, stream)
                # Conditional forecast from the local dipoles only. Keep ties.
                predictions = [electric.survey(length, pattern.cost, *row)[0]
                               for row in local["triples"]]
                observation = clock.compare(pattern, length, address, field, stream)
                readings = [spin.assay(pattern, field, n)[0] for n in (16, 32, 64)]
                homes[address]["trials"].append(
                    dict(length=length, paths=capacity, field=field, pairs=pairs, local=local,
                         dipole_prices=predictions, control=clock.controls(pattern, field),
                         observation=observation,
                         angular=readings, exchange=exchange.projected(pattern, field)))
    return dict(homes=homes, limit=electric.limit(pattern.cost),
                small=[electric.direct(pattern, n) for n in (4, 8)],
                copies=clock.COPIES, radius=clock.RADIUS, risk=72*clock.RISK)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
