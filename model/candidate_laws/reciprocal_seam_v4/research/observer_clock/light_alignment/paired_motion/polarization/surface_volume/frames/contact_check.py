"""Check the fork price against the returned A–B and B–K contacts."""

import json

import numpy as np

from ........openwave.row_27 import wake_clock
from .... import survey
from . import meter


def decode(ab, bk):
    """Two signed half prices, one from contrast and one from delay."""
    a, b = [np.asarray(hits)/meter.TRIALS for hits in (ab, bk)]
    for p in (a, b):
        if p.shape != (4,) or not np.all((meter.PAD < p) & (p < 1-meter.PAD)):
            raise ValueError("Incomplete contact records")
    if abs(.5-a[3]) > meter.PAD:
        raise ValueError("Colour reference is detuned")
    if abs(.5-b[3]) <= meter.PAD:
        raise ValueError("Missing sign of the charged detuning")
    ref = wake_clock.bounds(a[:3], a[3], meter.PAD)
    charged = wake_clock.bounds(b[:3], b[3], meter.PAD)
    lo, hi = ref["exchange"]
    if max(lo, charged["exchange"][0]) > min(hi, charged["exchange"][1]):
        raise ValueError("Incompatible local exchanges")
    square = np.square(charged["beat"])-np.square([hi, lo])
    if square[0] <= 0:
        raise ValueError("Unresolved frequency difference")
    ratio = np.array(charged["abs_r"])
    sign = np.sign(.5-b[3])
    return dict(reference=[lo, hi], beat=charged["beat"],
                contrast=np.sort(sign*ratio*[lo, hi]),
                delay=np.sort(sign*np.sqrt(square)))


def prices(zero, two):
    # For B to K the electric jump is −1. Hence d(0)−d(2) = 2χ.
    result = {}
    for key in ("contrast", "delay"):
        answer = 1.5*(zero[key]-two[key][::-1])
        if answer[0] <= 0:
            raise ValueError("Wrong orientation for the electric transfer")
        result[key] = answer
    return result


def run():
    data = survey.recover()
    rows = [wake_clock.returned(t) for t in (0, 2)]
    rates = []
    for row in rows:
        if row["source_cost"] != ["0"]*6:
            raise ValueError("Charged source is doing work on the two incident faces")
        rates.append([part["hops"]+[part["odd"]] for part in (row["AB"], row["BK"])])
    homes = {}
    for home in data.homes:
        rng = np.random.default_rng([2026120202, home, 29])
        hits = rng.binomial(meter.TRIALS, rates)
        readings = [decode(*counts) for counts in hits]
        homes[home] = dict(hits=hits, readings=readings, predicted=prices(*readings))
    return dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                contacts=survey.screen_patch.PIN, shots=meter.TRIALS, homes=homes)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
