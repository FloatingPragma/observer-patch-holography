"""Read a registered single-positive terminal pair or a recorded three-visit path."""

import argparse
import itertools
import json

import numpy as np

from . import rail_motion as motion
from .registration import HERE, digest


def receiver(report, name, position):
    x = np.array(report["panels"][name]["positions"][position])
    d = float(np.linalg.norm(x))
    return {
        "xyz": x.tolist(),
        "range": d,
        "unit_bearing": (x / d).tolist() if d > 1e-11 else None,
    }


def entry(report, i):
    return {
        "site": report["labels"][i],
        "home": report["guide"][i],
        **{h: receiver(report, h, i) for h in ("P", "Q")},
    }


def terminal(report, P, Q):
    if not isinstance(P, int) or not isinstance(Q, int):
        raise TypeError("Use integer field bins")
    i = motion.lookup(report["panels"]["P"], P)
    j = motion.lookup(report["panels"]["Q"], Q)
    if i != j:
        raise ValueError("The two reports do not identify a common placement")
    return entry(report, i)


def histories(report, signals, tags, route):
    if (
        len(route) != 4
        or route[0] != "G"
        or any(x not in report["labels"] for x in route)
    ):
        raise ValueError("Use G followed by three monitored locations in GABCDEHJKLF")
    path = motion.prefix(signals["edges"]).tolist()
    events = [entry(report, report["labels"].index(c)) for c in route]
    observation = next(
        t
        for t in tags["trials"]
        if t["marked"] and t["launch"] == report["guide"][0] and t["tag"] == "1"
    )
    counts = 0
    for fields, homes, p, q, passed, failed in observation["rows"]:
        if len(fields) != 2 or len(homes) != 2:
            raise ValueError("Two paired marks are required")
        e = [entry(report, path.index(f)) for f in fields]
        if [t["home"] for t in e] != homes:
            raise ValueError("Local electric records and sightings disagree")
        if e + [terminal(report, p, q)] == events[1:]:
            counts += passed + failed
    if not counts:
        raise ValueError("No such marked route was recorded in this sample")
    ts = report["clock"][:4]
    return {
        "route": route,
        "observed": counts,
        "attempts": tags["shots"],
        "events": events,
        "condition": "Times and velocities require transfer of matched triggers from unmarked clock replicas.",
        "modular_dates": ts,
        "secants": {
            h: [
                motion.secant(x[h]["xyz"], y[h]["xyz"], ts[i], ts[i + 1])
                for i, (x, y) in enumerate(itertools.pairwise(events))
            ]
            for h in ("P", "Q")
        },
    }


def load():
    r = motion.read("rail_motion")
    if any(digest(HERE / f) != h for f, h in r["inputs"].items()):
        raise ValueError("Registration does not match the calibrations")
    return r


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--bins", metavar=("P", "Q"), type=int, nargs=2)
    mode.add_argument("--route", metavar="GBAJ")
    a = parser.parse_args()
    r = load()
    try:
        result = (
            terminal(r, *a.bins)
            if a.bins
            else histories(
                r, motion.read("rail_signals"), motion.read("rail_tags"), a.route
            )
        )
    except ValueError as e:
        parser.error(str(e))
    print(
        json.dumps(
            {
                "scope": r["scope"],
                "frame_origins": {"P": "G", "Q": "H"},
                "result": result,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
