"""Impulse, one-count response and pulse calibration on a purchased charge."""

import json

import numpy as np

from ..joint_price import bath
from ..return_field import comparison as purchase, reference
from . import camera, comparison, electric, receiver, ruler


def active(data, survey, lower, paid, half):
    h = purchase.LOW if half else purchase.HIGH
    g = bath.G/(2 if half else 1)
    bounds = comparison.scalar(survey.points, data.edges, lower, reference.TICKS, half)
    if min(lower)*1000 < 123*reference.TICKS:
        raise ValueError("Check the uniform static floor")
    error = receiver.allowances(h, g, .123)
    loss = error["bin_loss"]+error["reserve"]
    measured = [bounds["lower"]-loss, bounds["upper"]+error["negative"]+loss]
    # Use the same input at half rate, including half the angular uncertainty.
    hits = {}
    for name, row in paid["rows"].items():
        upper = row["upper"]-(paid["hopping"]+purchase.ANGLE)/2 if half else row["upper"]
        minimum = .123 if half else paid["lower"]
        if not minimum < upper < h:
            raise ValueError("No acceptance estimate")
        hits[name] = (h-upper)/(h-minimum)
    return dict(credit=h, rate=g, success=hits, bounds=bounds,
                pulse_required=float(survey.trace)/h,
                energy_required=float(survey.trace)/bounds["upper"],
                measured=measured, errors=error)


def experiment():
    run, live, data, env, per_park = purchase.prepare()
    survey = ruler.recover(live)
    floor = np.minimum.reduce([lo for lo, _ in env.values()])-purchase.PAD
    rates = [active(data, survey, floor, run["result"], half) for half in (False, True)]
    sites = sorted(live)
    points, tensor, field = electric.register(survey, data, sites)
    for row, half in zip(rates, (False, True), strict=True):
        row["electric"] = electric.band(points, data.edges, floor, reference.TICKS, half)
        row["camera"] = camera.radial_test(electric.radii(points)/ruler.SCALE, data.edges,
                                            row["electric"], row["rate"], row["credit"])
    controls = []
    for park, levels in per_park["observers"].items():
        prices = levels.mean(axis=0)/reference.TICKS
        h, psi, line = receiver.stationary(data, prices)
        test = receiver.control(data, survey, h, psi, sites.index(1430), park)
        extra = electric.control(points, tensor, data, psi, h, line["energy"])
        controls.append(dict(park=park, electric=extra, **line, **test))
    return dict(manifest_sha256=run["manifest_sha256"], parks=run["parks"],
                active=len(live), silent=survey.silent, pulse_trace=float(survey.trace),
                rates=rates, controls=controls, electric=field)


if __name__ == "__main__":
    print(json.dumps(experiment(), indent=2, allow_nan=False))
