"""Check both home grounds and the signed free evolution on the same pair."""

import argparse
from dataclasses import replace
import json

import numpy as np

from .. import electric, reader, survey
from ..experiment import purchase
from ..survey import screen_inputs, screen_patch
from . import law, planes, response, spectrum


def separate(model, area):
    pair, e, _ = spectrum.solve(model.operator(separated=True))
    result = np.array([response.project(model, pair, phase, True) for phase in area.T])
    if np.max(abs(result)) > 1e-10:
        raise ValueError("Placement response from the scalar motion")
    return e


def trial(data, home, prices, error, wall, audit):
    model = law.Current(data, prices[data.terminals].mean(axis=1), wall)
    h = model.operator()
    pair, energy, residual = spectrum.solve(h)
    cut = .34 if wall else .162
    if energy > cut-.002 or 6*model.total+max(model.price) >= 8:
        raise ValueError("Check work and spectral thresholds")
    result = dict(energy=energy, residual=residual, reference=separate(model, model.area(0)))
    if audit:
        check = spectrum.index(h, cut)
        if check["negative"] != 2 or check["budget"] > 2000 or check["error"] > 1e-8:
            raise ValueError("Check the spectral separation")
        result["index"] = check
    result["purchase"] = purchase(dict(price=energy, floor=energy-1e-8), error)
    detector = model.instrument()
    balance = float(abs(detector.conj().T @ detector-h).sum(axis=1).max())
    if not balance < 1e-10:
        raise ValueError("Missing or repeated price")
    rates = reader.taps(detector, pair[:, 0])
    np.testing.assert_allclose(rates, np.sin(np.sqrt(energy)*np.array([2, 4]))**2,
                               rtol=0, atol=1e-9)
    result["detector"] = dict(error=balance, rates=rates,
                              sample=reader.bank(home, rates, 3+int(wall)))
    del detector
    result["motion"] = response.compare(model, h, pair, energy, data)
    return result


def experiment(audit=False):
    data = survey.recover()
    first, second, costs = electric.calibrate(data)
    step = np.array([np.sqrt(3), 1., 1.])/2
    measured = step*np.rint(data.optics/step)
    np.testing.assert_allclose(measured, data.positions, rtol=0, atol=1e-12)
    cases = {}
    for wall in (False, True):
        group = []
        for i, home in enumerate(data.homes):
            active = data if i else replace(data, positions=measured)
            bills = second if i else first
            group.append(trial(active, home, bills["terminal"], costs["error"], wall,
                               audit and i == 1))
        x, y = group
        for key in ("energy", "reference"):
            np.testing.assert_allclose(x[key], y[key], rtol=0, atol=1e-11)
        for key in ("gram", "ratios", "curvatures"):
            np.testing.assert_allclose(x["motion"][key], y["motion"][key], rtol=0, atol=1e-9)
        cases["wall" if wall else "open"] = group
    return dict(manifest=screen_inputs.MANIFEST, extract=screen_inputs.EXTRACT,
                contacts=screen_patch.PIN, homes=data.homes, error=costs["error"],
                rectangles=planes.rectangles(data), cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true", help="multiply back both spectral factors")
    print(json.dumps(experiment(parser.parse_args().audit), indent=2, allow_nan=False))
