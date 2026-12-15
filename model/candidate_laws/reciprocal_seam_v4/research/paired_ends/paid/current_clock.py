"""Try the rim energy and speed premise on a registered v4 ten-holder release."""

import json
from math import acos, cos, sin

import numpy as np

from ....openwave.row_26 import timelike_probe as probe
from ....openwave.row_30 import waves
from . import read, return_clock


def compare(currents, frequencies, neutral, transfer):
    """Use only the two local hits per test, return counts and sharp transfers."""
    for probabilities, shape in ((currents, (3, 2)), ([neutral, transfer], (2,))):
        x = np.asarray(probabilities)
        if x.shape != shape or not np.all((0 <= x) & (x <= 1)):
            raise ValueError("Invalid local rates")
    if min(neutral, transfer) <= waves.EPS:
        raise read.Unresolved("Unresolved sharp transfer")
    edge = np.array([-1., 1.])
    c = np.sqrt(neutral+edge*waves.EPS)
    p = transfer+edge*waves.EPS
    g, energy, gap = [], [], []
    for hits, clock in zip(currents, frequencies, strict=True):
        returns = np.asarray(clock["returns"])
        if returns.shape != (2, 3) or not np.all((0 <= returns) & (returns <= 1)):
            raise ValueError("Invalid return panel")
        x = clock["fringes"][0]
        if not 5*waves.EPS < 5*x-1 <= 1+5*waves.EPS:
            raise read.Unresolved("Positive spatial cosine required")
        # The two directions are independent launches of the same labelled speed.
        v = 5*abs(hits[1]-hits[0])+10*probe.ERROR*edge
        g.append(return_clock.gamma(v/c[::-1]))
        lo, hi = waves.time(clock, 2)
        if not 0 < lo <= hi < np.pi/4:
            raise read.Unresolved("Need the first spectral branch")
        energy.append(np.array([lo, hi]))
        # Eliminate the unknown pitch using the signed-current identity.
        rad = p**2-(v[::-1]*[sin(hi), sin(lo)])**2
        if rad[0] <= 0:
            raise read.Unresolved("Ambiguous spatial branch")
        terms = [cos(hi), cos(lo)]+p-np.sqrt(rad[::-1])
        if not 0 < terms[0] <= terms[1] < 1:
            raise read.Unresolved("No resolved positive half splitting")
        gap.append([acos(x) for x in terms[::-1]])
    slopes = []
    for i in (0, 1):
        diff = g[i+1]-g[i][::-1]
        delta = energy[i+1]-energy[i][::-1]
        if min(diff[0], delta[0]) <= 0:
            raise read.Unresolved("Unresolved speed or energy increment")
        slopes.append(delta/diff[::-1])
    return dict(prices=slopes, common=read.intersects(*slopes), gap=gap)


def replay():
    links = waves.wiring(False)
    neutral = waves.guide(links, None)["transfer"]
    control = probe.read()
    reports, records = [], []
    for arm in control["arms"]:
        s, ix, _ = waves.short.alternating(links, arm["f"], waves.PATH)
        transfer = float(abs(s.evolve(1, np.eye(10)[ix[4]])[ix[5]])**2)
        for i in (0, 1):
            trials = [pair[i] for pair in arm["pairs"]]
            clocks = [waves.rates(s, ix, trial["pitch"]) for trial in trials]
            hits = [np.array(trial["hits"])[:, 1] for trial in trials]
            result = compare(hits, clocks, neutral, transfer)
            rest = waves.rates(s, ix, 0.)
            held = waves.time(rest, 2)
            predicted = [max(x[0] for x in result["gap"]), min(x[1] for x in result["gap"])]
            label = dict(field=arm["f"], direction=1-2*i)
            reports.append(dict(**label, **result, predicted=predicted, held=held,
                                matches=read.intersects(*result["gap"], held)))
            records.append(dict(**label, manifest_sha256=control["manifest_sha256"],
                                holders=control["holders"], neutral=neutral, transfer=transfer,
                                currents=hits, frequencies=clocks, rest=rest))
    return reports, records


if __name__ == "__main__":
    reports, records = replay()
    print(json.dumps(dict(summary=reports, records=records), indent=2, default=lambda x: x.tolist()))
