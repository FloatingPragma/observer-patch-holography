"""Print the forecasts and independent local records with all calibrations."""

import json

from . import audit, forecast, kinetic, kinetic_plan, machine, receivers, remote, remote_plan


def replay():
    traffic = forecast.plan()
    cal = traffic["calibration"]
    moving = kinetic_plan.forecast_lines(cal)
    donor = remote_plan.forecast(cal["gain"], moving["dial"]["impulse"])
    return dict(source=machine.strict(), visits=traffic, observed=receivers.sample(traffic),
                motion=moving, prices=kinetic.sample(moving), predicted=donor,
                measured=remote.compare(donor),
                transfers=[audit.transfer(n, f, k) for f in forecast.FIELDS
                           for n, k in ((2, 1), (3, 1), (4, 1), (2, 2))],
                controls=[audit.controls(f) for f in forecast.FIELDS])


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, allow_nan=False))
