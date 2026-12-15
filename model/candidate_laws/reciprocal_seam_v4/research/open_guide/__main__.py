"""Print the forecasts, simulated records, local reserve checks and changed releases."""

import json

from ..source_motion import crossing
from . import balance, exchange, lane, ordinary, predict, return_clock, spin_plan, validation, wires


def replay():
    training = predict.sample()
    expected = predict.forecast(training)
    angles = spin_plan.forecast()
    return dict(source=lane.strict(), feeds=ordinary.feeds(), baseline=ordinary.comparison(),
                training=training, predicted=expected,
                observed=validation.validate(expected), clock=return_clock.sample(),
                surcharge=return_clock.sample(delta=1/16), balance=balance.sample(),
                controls=[return_clock.controls(f) for f in predict.FIELDS],
                chart=crossing.chart(), angles=angles, exchange=exchange.sample(angles),
                wires=[dict(size=n, field=f, offers=k, **wires.audit(n, f, k))
                       for n, k in ((2, 1), (3, 1), (4, 1), (2, 2)) for f in predict.FIELDS])


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, allow_nan=False))
