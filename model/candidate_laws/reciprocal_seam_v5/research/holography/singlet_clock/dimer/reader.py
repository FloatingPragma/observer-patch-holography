"""Compare stop-blind detector counts, retaining clock ties and lost arrivals."""

import json

import numpy as np

from .. import replay
from . import dates, enclose, guides


def decode():
    data = json.loads((replay.HERE / "dimer/counts.json").read_bytes())
    assert data["copies"] == dates.COPIES and data["collider"] == replay.VERSION
    assert data["manifest"] == guides.route.lens.stream.PIN
    for guide, run in zip(guides.guides(), data["runs"], strict=True):
        assert tuple(run["homes"]) == guide.homes and tuple(run["ranks"]) == guide.ranks
        tags = [dates.read(guide, p) for p in run["panels"]]
        yield guide, run, tags


def flights(run, tags):
    out = {}
    for trial in run["flights"]:
        for gradient, report in zip((0, .4), trial["launches"], strict=True):
            key = trial["contrast"], gradient, tags[trial["tag"]]
            out.setdefault(key, {})[trial["kind"]] = {
                k: v/dates.COPIES for k, v in report.items()}
    for key, banks in sorted(out.items()):
        free, ref, copied = (banks[k] for k in ("free", "independent", "copied"))
        upper = (ref["far"]+dates.ERROR)/(1-ref["same"]-dates.ERROR)
        yield key, free, ref, copied, upper


def cross(counts):
    a, b, c, d = counts
    return complex(a-b, d-c)/(2*dates.COPIES)


def beats(guide, run, tags):
    data = {}
    for trial in run["beats"]:
        for detector in ("charge", "adjacent"):
            key = len(guide.groups), trial["contrast"]
            data.setdefault((key, detector), {})[tags[trial["tag"]]] = cross(trial[detector])
    for (key, detector), points in sorted(data.items()):
        (a, _), (b, _) = enclose.TARGETS[key]
        for t, z in sorted(points.items()):
            if t:
                z0 = points[0]
                expected = z0*np.exp(-1j*(b-a)*t/1e9)
                error = 2*np.sqrt(2)*dates.ERROR
                yield dict(key=key, detector=detector, t=t, start=abs(z0), stop=abs(z),
                           rotating=abs(z-expected)-error-2e-9*t,
                           modulus=abs(abs(z)-abs(z0))-error)


if __name__ == "__main__":
    for guide, run, tags in decode():
        print("Level", guide.level, "neutral dates", tags)
        for key, free, ref, copied, upper in flights(run, tags):
            print(key, "close, far, contact, independent, after discards, copied",
                  *(round(p, 5) for p in (free["close"], free["far"], free["contact"],
                                           ref["far"], upper, copied["far"])))
        for row in beats(guide, run, tags):
            print(row["key"], row["detector"], row["t"],
                  *(round(row[k], 5) for k in ("start", "stop", "rotating", "modulus")))
