"""Read the spin response of the paid charge with scalar controls on both charts."""

import json

import numpy as np

from ... import survey
from .. import loop, motion, supply, transport
from . import calibration, echo, pulse


def verify(home):
    arms = home["calibrations"]
    for row in arms.values():
        if min(row["euclidean"]) < .02:
            raise ValueError("Check the Euclidean comparison")
    for key in ("full", "half"):
        if arms[key]["error"][0] <= arms[key]["combined"][0]:
            raise ValueError("A finite kick looked linear at the held direction")
    slope = arms["slope"]
    if np.any(slope["error"] > slope["combined"]):
        raise ValueError("The mixed pulse fell outside the predicted interval")
    if home["bypass"] > 1e-12:
        raise ValueError("Check copy cancellation")
    turn = home["turn"]
    e = 8*turn["error"]
    if e > 1e-7:
        raise ValueError("The occupied echo is unresolved")
    if turn["certificate"]["second"] > .002:
        raise ValueError("The doublet is poorly resolved")
    prior = dict(once=.5, twice=1., other=1., four=0., returned=1., order=1.,
                 same=[0., .25, .75], opposite=[.125, .125, .75], label=[.125, .125, .75])
    for key, value in prior.items():
        obs = turn["counts"][key]/motion.COPIES
        if np.max(abs(obs-turn["rates"][key])) > motion.pad():
            raise ValueError("The charge counts missed the simulated frequency")
        if np.max(abs(obs-value)) > motion.pad()+e+8*turn["cosine"]:
            raise ValueError("Check the order, sign or crossing")
    lo, hi = turn["clock"]["interval"]
    if not lo < 1/36 < hi:
        raise ValueError("The post-turn comparison failed")


def run():
    data = survey.recover()
    bias = loop.selection()["bias"]
    if bias != (-2, -1):
        raise ValueError("The prior electric comparison changed")
    result = dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                  contacts=survey.screen_patch.PIN, copies=motion.COPIES, risk=motion.RISK,
                  held=pulse.MIXED, homes={})
    for i, home in enumerate(data.homes):
        ports = transport.build(data, optical=i == 0)
        bounds = pulse.error(ports)
        rng = np.random.default_rng([2026120202, home, 3])
        signals = pulse.observed(ports, audit=True)
        measured = {k: calibration.trial(row, rng, bounds["slope"] if k == "slope" else 0.)
                    for k, row in signals.items()}
        comparison = pulse.observed(ports, vector=False)
        bypass = max(np.max(abs(a)) for a in comparison.values())
        h = transport.hamiltonian(ports.operator(), supply.price(bias))
        source, _ = pulse.ends(ports)
        trial = echo.trial(signals["slope"], measured["slope"], rng, h, source)
        record = dict(bounds=bounds, chart=ports.census(), calibrations=measured,
                      bypass=bypass, turn=trial)
        verify(record)
        result["homes"][home] = record
    if len(result["homes"]) != 2:
        raise ValueError("Missing second reconstruction")
    return result


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
