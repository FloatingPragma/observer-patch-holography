"""Three kinematic mass readers on a registered path.

The third decoder combines the stagger imbalance with one temporal phase.
It takes no translation ratio or upper-branch launch. For n=1 the neighbouring
sign reconstruction also uses the two-site translated event.
"""

import argparse
from cmath import phase
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import atan, cos, sin, sqrt, tan
from pathlib import Path

import numpy as np

from ...runner import check
from ..calibration import inertia
from ..slice202 import guide
from .action import START, PHASES

HERE = Path(__file__).parent


def swapped(x, j):
    return tuple(sorted(j + 1 if i == j else j if i == j + 1 else i for i in x))


def neighbours(x):
    # Matrix row of the separate stagger charges before an even matching.
    for j in sorted({a - d for a in x for d in range(3)}):
        a, b = swapped(x, j), swapped(x, j + 1)
        ab = swapped(a, j + 1)
        ba = swapped(b, j)
        yield j, a, b, swapped(ab, j), ab, ba


def sign_reader(field, x):
    q = [0j, 0j]
    for j, a, b, c, ab, ba in neighbours(x):
        q[j % 2] += (
            3 * field[x]
            - field[a]
            - field[b]
            - field[c]
            + (-1) ** j * 1j * (field[ab] - field[ba])
        )
    even, odd = (a / field[x] for a in q)
    assert max(abs(even.imag), abs(odd.imag)) < 1e-10
    return float(even.real), float(odd.real)


def launch_meter(z, even, odd):
    p = phase(z) / 2
    speed = (even - odd) / (even + odd)
    assert 0 < speed < 1 and abs(abs(z) - 1) < 1e-10
    momentum = sin(p)
    energy = momentum / speed
    return dict(
        momentum=momentum,
        speed=speed,
        energy=energy,
        mass=sqrt(energy**2 - momentum**2),
        predicted_beat=4 * atan(cos(p) / energy),
    )


def beat_meter(z, low, high):
    p = phase(z) / 2
    beat = abs(phase(low / high))
    energy = cos(p) / tan(beat / 4)
    momentum = sin(p)
    return dict(
        beat=beat,
        energy=energy,
        mass=sqrt(energy**2 - momentum**2),
        speed=momentum / energy,
    )


def gain_meter(even, odd, low):
    """Eliminate the spatial phase on the lower branch of the v4 dispersion."""
    u = (even - odd) / (even + odd)
    w = -phase(low)
    assert 0 < w < 3.142 and 0 < u < 1
    inverse = (1 / sqrt(1 - u * u) - cos(w / 2)) / sin(w / 2)
    return dict(
        speed=u, gain=w, inertia=1 / inverse, predicted_rest_gap=4 * atan(inverse)
    )


def packet():
    data = (HERE.parent / "calibration" / "trio.json").read_bytes()
    measured = json.loads(data)
    a, b = [2 * Fraction(x) + 4 * Fraction(y) for x, y in measured["signs"]]
    assert (a + b) / 2 == Fraction(measured["q"])
    v = (a - b) / (a + b)
    return dict(
        source_sha256=sha256(data).hexdigest(),
        manifest_sha256=measured["manifest_sha256"],
        signs=measured["signs"],
        speed=str(v),
        shift=float(v * measured["alternating_counts"]),
    )


def trial(n, t):
    width = n + 8
    words = list(combinations(range(width), n))
    x = tuple(range(4, n + 4))
    right = tuple(i + 2 for i in x)
    region = sorted({x, right, *[w for _, *ws in neighbours(x) for w in ws]})
    v = np.array([inertia.study.amplitude(w, t) for w in words])
    v /= np.linalg.norm(v)
    ref = np.ones(len(words)) / sqrt(len(words))
    raw = ref[:, None] + v[:, None] * PHASES
    weights = np.sum(abs(raw) ** 2, axis=0)
    assert min(weights) > 1e-9
    inputs = raw / np.sqrt(weights)
    i = words.index(x)
    probs = abs(inputs[[words.index(w) for w in region]]) ** 2
    # The final two outputs are held out of the sign and translation readout.
    stops = []
    current = inputs.copy()
    for _ in range(2):
        inertia.sweep(current, words, width)
        stops.append(abs(current[i]) ** 2)
    reports = np.vstack([probs, stops])
    cross = (reports * weights) @ PHASES.conj() / 4
    field = dict(zip(region, cross[:-2], strict=True))
    even, odd = sign_reader(field, x)
    z = field[right] / field[x]
    l1, l2 = cross[-2:] / field[x]
    assert abs(l1 * l1 - l2) < 1e-10 and abs(abs(l1) - 1) < 1e-10

    def pair(z):
        return [float(z.real), float(z.imag)]

    return dict(
        t=t,
        outputs=[list(w) for w in region],
        weights=weights.tolist(),
        probabilities=reports.tolist(),
        initial_visibility=float(abs(field[x])),
        even=even,
        odd=odd,
        shift=pair(z),
        one=pair(l1),
        two=pair(l2),
    )


def observations(n, m):
    r = sqrt(m * m - 1 - n * n)
    low = trial(n, (1 + m + r) / 2)
    high = trial(n, (1 - m + r) / 2)
    z = complex(*low["shift"])
    assert abs(z - complex(*high["shift"])) < 1e-10
    first = launch_meter(z, low["even"], low["odd"])
    second = beat_meter(z, complex(*low["one"]), complex(*high["one"]))
    third = gain_meter(low["even"], low["odd"], complex(*low["one"]))
    assert abs(first["mass"] - third["inertia"]) < 1e-10
    prediction = 4 * atan(1 / first["mass"])
    assert abs(first["predicted_beat"] - second["beat"]) < 1e-10
    assert abs(first["mass"] - second["mass"]) < 1e-10
    assert (
        abs(
            (high["even"] - high["odd"]) / (high["even"] + high["odd"]) + first["speed"]
        )
        < 1e-10
    )
    return dict(
        sweeps_per_cell=m,
        launch=first,
        beat=second,
        gain=third,
        predicted_rest_gap=prediction,
        low=low,
        high=high,
    )


def read():
    path = json.loads((guide.HERE / "guide.json").read_bytes())
    manifest = (guide.HERE / "receipts/level202-r13952/manifest.json").read_bytes()
    assert sha256(manifest).hexdigest() == path["manifest_sha256"] == guide.PIN
    schedule = guide.schedule(path["source_offsets"], path["priorities"])
    assert (
        schedule == path["schedule"]
        and schedule["sweep_counts"] == 7
        and schedule["first_parity"] == START % 2
    )
    held = json.loads((HERE / "action.json").read_bytes())
    groups = []
    for n in (1, 2, 3, 9):
        moving = [observations(n, m) for m in ((4, 5) if n < 9 else (11, 12))]
        rest = trial(n, 0.5)
        gap = abs(phase(complex(*rest["one"])))
        for row in moving:
            assert abs(row["predicted_rest_gap"] - gap) < 1e-10
        groups.append(
            dict(
                uppers=n,
                sites=path["source_offsets"][START : START + n + 8],
                moving=moving,
                stationary=rest,
                rest_gap=gap,
            )
        )
    comparisons = []
    for j, m in enumerate((4, 5)):
        run = held["runs"][j]
        assert run["sweeps"] == m

        def chart_action(n):
            measurement = groups[n - 1]["moving"][j]["launch"]
            return measurement["momentum"] / m - measurement["energy"]

        for record in run["records"]:
            split = record["split"]
            delta = chart_action(3) - sum(chart_action(n) for n in split)
            assert abs(delta) < 1e-9 and record["moving_phase"] > 0.01
            comparisons.append(
                dict(
                    sweeps=m,
                    split=split,
                    chart_phase=m * delta,
                    observed_phase=record["moving_phase"],
                )
            )
    return dict(
        release=json.loads(manifest)["release"],
        manifest_sha256=guide.PIN,
        action_source_sha256=sha256((HERE / "action.json").read_bytes()).hexdigest(),
        first_site=START,
        stops=[0, 7, 14],
        groups=groups,
        comparisons=comparisons,
        protected_packet=packet(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("checks required")
    result = read()
    dest = Path(__file__).with_suffix(".json")
    if args.write:
        dest.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    check(result, json.loads(dest.read_bytes()))
    print("Three inertia readers, held rest comparisons and phase controls verified")
