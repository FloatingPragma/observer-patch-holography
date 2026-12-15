"""Emit complete clock and motion counts, the delivery comparison and schedule tests."""

import json

from ..chart_links import source
from . import bounds, cable, clocks, frequency, order, routing, sites, spin, transfer


def replay():
    arrival = frequency.sample()
    plan = frequency.predict(arrival)
    fields = frequency.FIELDS
    clock = clocks.sample()
    return dict(delivery=cable.panel(), blocks=[cable.certify(j, f) for j in range(1, 6)
                                               for f in fields],
                orbit=[routing.census(f) for f in fields], motion=arrival, clock=clock,
                transfer=transfer.sample(clock),
                predicted=plan, detected=sites.sample(plan), occupied=sites.occupied(),
                preparation=source.prepare()[1], spin=[spin.audit(f) for f in fields],
                schedule=order.audit(), precise=[bounds.check(f) for f in fields],
                unit_shift=bounds.shortest())


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, allow_nan=False))
