"""Read the source and duration before the preparation key. Compare two rate ratios."""

from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from . import inverse


def observations():
    return json.loads(Path(__file__).with_name("counts.json").read_bytes())


def ratio(interval, reference):
    a, b = interval
    x, y = reference
    return a/y, b/x if x else np.inf


def results(data, resolution=None):
    ref = {(x["sender"], x["mark"]): x for x in data["calibration"]}
    fits = {}
    tallies = {}
    n = data["copies"]
    for row in data["trials"]:
        probe = row["sender"], row["mark"]
        calibration = ref[probe]
        u = inverse.source(calibration["rates"], row["banks"][0], n, resolution=resolution)
        intervals = inverse.elapsed(row["banks"], calibration["links"], n, resolution=resolution)
        # All narrow intervals lie in one unwrapped domain, including the reduced precisions.
        (duration,) = intervals
        w, axis, setting = row["key"]
        fits[probe, axis, setting, w] = u, duration
        if row["paired"] is not None:
            p = row["paired"]
            tallies[axis, w] = inverse.paired_rate(p["ticks"], p["pairs"])
    assert len(fits) == 144 and len(tallies) == inverse.TAPES
    for (probe, axis, setting, w), (u, t) in fits.items():
        relative = ratio(t, fits[probe, axis, setting, "0"][1])
        rate = ratio(tallies[axis, w], tallies[axis, "0"])
        yield probe, axis, setting, w, u, t, relative, rate


def summary(data, resolution=None):
    groups = defaultdict(list)
    for _, _, setting, w, u, t, relative, rate in results(data, resolution):
        if setting == "copied":
            assert t == (0., 90.)
            continue
        separate = relative[0] > rate[1] or relative[1] < rate[0]
        groups[setting, w].append([*relative, *rate, separate, u.radius])
    for key, items in sorted(groups.items()):
        bounds = np.asarray(items)
        yield key, (bounds[:, 0].min(), bounds[:, 1].max()), (
            bounds[:, 2].min(), bounds[:, 3].max()), int(bounds[:, 4].sum()), bounds[:, 5].max()


if __name__ == "__main__":
    data = observations()
    for key, flight, paired, excluded, radius in summary(data):
        print(*key, np.round(flight, 7), np.round(paired, 7), excluded, round(radius, 8))
    for k in (24, 28, 32, 36, 40, 42):
        total = sum(bad for (setting, w), _, _, bad, _ in summary(data, 2**k)
                    if setting == "ordinary" and w != "0")
        print(k, total)
