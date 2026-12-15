"""Print preparations, simulated counts, calibrated intervals and changed-law checks."""

import json

from ..native_pairs import clocks
from . import crossing, delivery, forecast, fringe, guide, motion, pulse
from . import receivers, reference, twist, wiring


def replay():
    moved = motion.sample()
    plans = motion.predict(moved)
    shifts = reference.sample()
    predictions = forecast.forecast(shifts, clocks.sample()["angle"])
    return dict(preparations=[guide.prepare(f)[1] for f in motion.FIELDS],
                motion=moved, predicted=plans, observed=receivers.test_plan(plans),
                changes=receivers.removals(), fringe=fringe.sample(), pulse=pulse.sample(),
                added_cost=pulse.sample(even=1/108), activation=shifts,
                localization=[reference.localized(f) for f in motion.FIELDS],
                twisted=twist.sample(predictions), chart=crossing.chart(),
                turns=[crossing.arrive(f) for f in motion.FIELDS],
                exchange=[crossing.coincidence(f, seed=997-f) for f in motion.FIELDS],
                original=wiring.audit(), paid=wiring.audit(funded=True),
                closed=wiring.audit(loop=True), curl=wiring.curl(), delivery=delivery.audit())


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, allow_nan=False))
