"""Open the registered charge detector after the neutral prediction."""

import json

import numpy as np

from .... import survey
from ... import motion, transport
from ...fixed_fork import balance, fork
from .. import wall
from . import forecast, meter, routing, spin


def observe(bank):
    """Actual transfer on named tags and frames, without the character reduction."""
    p = bank.ports.positions
    envelope = np.exp(wall.PITCH*(1j*p[:, 0]-p[:, 2]))
    v = envelope/np.linalg.norm(envelope)
    tags = np.array([[1., -1j], [1., 1j]])/np.sqrt(2)
    launch = np.column_stack([bank.column(v, tag) for tag in tags])
    q = bank.ports.operator()
    q.eliminate_zeros()
    mus = meter.moments(q, launch, bank.ports.limit)
    prices, seats = meter.price_table(bank.ports.limit)
    opened = seats[:, 1, 0]
    z = opened*np.exp(-1j*wall.continuum.STOP*prices[:, 0])
    w = meter.weights(mus)
    response = z @ w
    return dict(accepted=opened @ w, quadratures=np.column_stack((response.real, response.imag)))


def check_tag(reading, prediction, rng):
    result = wall.compare_tags(rng, reading)
    if np.max(abs(result["difference"])) > prediction["difference_width"]:
        raise ValueError("The tag contrast survived the frame sum")
    error = np.max(abs(result["observed"]-prediction["quadratures"]))
    if error > prediction["width"]:
        raise ValueError("The full charge reading missed the local forecast")
    return dict(**result, error=error)


def independent(bank, home, readings):
    """Compare local intervals with signed transfers and neutral conversion at rest."""
    links, gain = fork.capacity(bank.ports.limit)
    rng = np.random.default_rng([2026120202, home, 25])
    rate = bank.ports.weights.min()
    store = balance.experiments(links, gain, rate, rng)
    costs = {}
    for branch, name in (("training", "balanced"), ("shorter", "short"), ("shifted", "offset")):
        costs[name] = {}
        for arm, key in (("withdraw", "hole"), ("add", "add")):
            direct = store[branch]["singles"][arm]["price"]
            inferred = readings[name]["result"][key]
            if max(direct[0], inferred[0]) > min(direct[1], inferred[1]):
                raise ValueError("Motion and the resting store disagree")
            costs[name][key] = direct
    centre = store["scan"][-2]
    return dict(costs=costs, stop32=centre[32], stop64=centre[64],
                shorter_margin=store["control"][32]["margin"])


def run():
    data, part, large, receipt = forecast.prepare()
    local = meter.scan(part, data.homes)
    _, images = routing.centred(large.original)
    turns = spin.compare(part, routing.chart.GROUP, images, data.homes)
    neutral = forecast.neutral(large)
    predictions = {home: forecast.predict(neutral, large.ports.limit, record["balanced"]["result"])
                   for home, record in local.items()}
    active = observe(large)
    baseline = observe(routing.build(large.original, 2))
    homes = {}
    for home in data.homes:
        rng = np.random.default_rng([2026120202, home, 26])
        measured = check_tag(active, predictions[home], rng)
        original = wall.compare_tags(rng, baseline)
        if max(abs(original["difference"])) <= predictions[home]["difference_width"]:
            raise ValueError("Control also passed the contrast test")
        homes[home] = dict(prediction=predictions[home], measured=measured, original=original,
                           independent=independent(part, home, local[home]), turns=turns[home])
    return dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                contacts=survey.screen_patch.PIN, sets=receipt, trials=motion.COPIES,
                active=active, baseline=baseline, homes=homes)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
