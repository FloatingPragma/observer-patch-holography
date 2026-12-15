"""Print the forecasts and independent local records with all calibrations."""

import json

from . import arrival, audit, catch, closed_plan, complement, forecast, fork, kinetic, kinetic_plan
from . import local_recoil, local_work, machine, receivers, remote, remote_plan, reversal


def joined(impulse):
    observed = closed_plan.sample()
    expected = closed_plan.predict(observed)
    mid = arrival.clocks()
    stops = arrival.forecast(mid)
    return dict(observed=observed, predictions=expected, reversal=reversal.sample(expected),
                middle=mid, stops=stops, catches=catch.sample(stops), changes=catch.controls(stops),
                shifted=reversal.sample(expected, shift=1/108, seed=1117),
                work=local_work.sample(), recoil=local_recoil.sample(impulse),
                transfer=[complement.audit(*p) for p in closed_plan.SETTINGS],
                exchange=complement.sample(), fork=fork.check_ports(),
                angular=[fork.transfer(f) for f in forecast.FIELDS])


def replay():
    traffic = forecast.plan()
    cal = traffic["calibration"]
    moving = kinetic_plan.forecast_lines(cal)
    donor = remote_plan.forecast(cal["gain"], moving["dial"]["impulse"])
    return dict(source=machine.strict(), visits=traffic, observed=receivers.sample(traffic),
                joined=joined(moving["dial"]["impulse"]),
                motion=moving, prices=kinetic.sample(moving), predicted=donor,
                measured=remote.compare(donor),
                transfers=[audit.transfer(n, f, k) for f in forecast.FIELDS
                           for n, k in ((2, 1), (3, 1), (4, 1), (2, 2))],
                controls=[audit.controls(f) for f in forecast.FIELDS])


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, allow_nan=False))
