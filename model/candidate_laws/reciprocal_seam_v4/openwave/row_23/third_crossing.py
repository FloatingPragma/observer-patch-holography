"""Read a second charge increment on the first reachable unmonitored appointment."""

import json
from math import acos, atan, cos, log, sqrt, tan
from pathlib import Path

from flint import arb, ctx
import numpy as np
from scipy.linalg import expm

from ... import dynamics
from ..rest_reference import electric_gap as eg, occupancy_gap as og

OUT = Path(__file__).with_suffix(".json")
RESOLUTION = 1e-6


def replay(arm, f, shift=0.0, surcharge=0.0):
    """The changed controls add a 23 price, or an outer fee per unlike contact."""
    homes = arm["holders"]
    order = np.argsort(arm["ranks"])
    links = [tuple(homes[k : k + 2]) for k in order]
    s = dynamics.Sector(links, dict(zip(homes, (5, 5, 0, 0), strict=True)), [f, 0, 0])
    centre, outer = s.layers
    assert centre == (0,) and outer == (1, 2) and order[0] == 1
    ids = [s.owners.index(i) for i in homes]
    legs = [tuple(i for i, k in enumerate(ids) if word[k]) for word in s.words]
    mid = legs.index((1, 3))
    last = legs.index((2, 3))
    assert s.swaps[0, mid] == last
    fee = np.array(
        [int((0 in z) != (1 in z)) + int((2 in z) != (3 in z)) for z in legs]
    )
    v = s.launch()
    seat = []
    for layer in (centre, outer, centre):
        h = s._generator(layer)
        h[last, last] += shift
        if layer == outer:
            h += surcharge * np.diag(fee)
        v = expm(-1j * h) @ v
        seat.append(
            float(sum(abs(a) ** 2 for z, a in zip(legs, v, strict=True) if 2 in z))
        )
    x, y = v[mid], v[last]
    return dict(
        seat=seat,
        flag=float(abs(x) ** 2 + abs(y) ** 2),
        double=float(abs(y) ** 2),
        odd_flag=float(abs(x - y) ** 2 / 2),
    )


def first(p, o):
    """Active 01 to 02 crossing, with exchange on its short branch."""
    r = (arb(1) / 2 - o) / p
    k = (1 + r * r).sqrt()
    g = (p.sqrt() * k).asin() / k
    return r, g, 2 * g * r


def signed(row):
    def rate(key):
        return arb(row[key], RESOLUTION)

    return (rate("flag") / 2 - rate("odd_flag")) / rate("double")


def predict(f, p0, g, b, delta):
    """Seat 2 at the third write, inferred from the two end calibrations."""

    def hop(x):
        w = (g * g + x * x / 4).sqrt()
        return (g * w.sin() / w) ** 2

    def angle(x, p):
        return (x / (2 * g) * (p / (1 - p)).sqrt()).asin()

    a = b + delta * f / 3
    p = hop(a)
    phase = a + 2 * angle(a, p) + 2 * g + b - 2 * angle(b, p0)
    r = 1 - p0
    return p * (
        (1 - p) * (1 + r * r + 2 * r * phase.cos()) + p0 * r + p0 * p0 * hop(a + delta)
    )


def imitate(f, target, changed):
    """Outer fee that spoofs the changed seat-2 rate at write three."""
    a, b = (2 * f + 3) / 36, 1 / 12
    g = dynamics.RATE

    def theta(x):
        w = sqrt(g * g + x * x / 4)
        return atan(x * tan(w) / (2 * w))

    phase = a + 2 * theta(a) + 2 * g + b - 2 * theta(b)
    native = target["seat"][2]
    p = target["seat"][0]
    r = target["seat"][1] / p
    return (acos(cos(phase) + (changed - native) / (2 * p * (1 - p) * r)) - phase) / 2


def report():
    inputs = json.loads(eg.INPUT.read_bytes())
    received = json.loads(og.OUT.read_bytes())
    data = received["input"]
    assert inputs["manifest"] == data["manifest_sha256"] == eg.sg.PIN
    assert inputs["packet"] == eg.PIN and received["pins"] == og.PINS
    eps = sqrt(log(3200) / (2 * inputs["copies"])) + 1e-12
    held = received["allowance"]
    paths = []
    with ctx.workprec(120):
        for arm in inputs["arms"]:
            records = {}
            for f, n, o in arm["hits"]:
                p = arb(n / inputs["copies"], eps)
                records[f] = (p, *first(p, arb(o / inputs["copies"], eps)))
            p0, r0, g, b = records[0]
            span = r0 - records[-3][1]
            delta = b - records[-3][3]
            rows = []
            for f in records:
                predicted = predict(f, p0, g, b, delta)
                trials = {}
                for kind in ("native", "screened"):
                    trial = next(
                        t
                        for t in data["rows"]
                        if t["holders"] == arm["holders"]
                        and t["f"] == f
                        and t["kind"] == kind
                    )
                    value = trial["hits"][2] / data["copies"]
                    model = replay(arm, f, shift=0.0 if kind == "native" else -f / 18)
                    trials[kind] = dict(
                        measured=value,
                        passes=bool(predicted.overlaps(arb(value, held))),
                        replay=model,
                        relative=eg.endpoints((signed(model) - records[f][1]) / span),
                    )
                fee = imitate(
                    f,
                    trials["native"]["replay"],
                    trials["screened"]["replay"]["seat"][2],
                )
                mimic = replay(arm, f, surcharge=fee)
                rows.append(
                    dict(
                        f=f,
                        prediction=eg.endpoints(predicted),
                        **trials,
                        fee=fee,
                        imitated=mimic["seat"][2],
                        fee_relative=eg.endpoints(
                            (signed(mimic) - records[f][1]) / span
                        ),
                    )
                )
            paths.append(
                dict(
                    holders=arm["holders"],
                    chi_over_g=eg.endpoints(span / 9),
                    g=eg.endpoints(g),
                    rows=rows,
                )
            )
    return dict(
        manifest=inputs["manifest"],
        calibration=inputs["packet"],
        held=og.PINS["records.json"],
        first_tolerance=eps,
        third_tolerance=held,
        sign_tolerance=RESOLUTION,
        paths=paths,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
