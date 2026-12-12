"""An exterior variance reading predicts the response on three release rings."""

from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import json

import numpy as np

from ...row_26.vacuum_release.clock_gradient import reader, gradient
from ...row_26.vacuum_release.cone.lattice import VERTICES
from .pulses import require, circuits, rim

STATIONS = (9, 43, 21)
SIGNALS = (1, 289)
LISTENER = (260, 304)


def advance(s, q, phi):
    """Differences on each seam drive the local flux. No numerical mode sums."""
    new = defaultdict(Q, phi)
    for f, x in q.items():
        for g in s.dual[f]:
            new[f] -= x / 3
            new[g] += x / 3
    return {f: q.get(f, 0) + y / (3 * s.full.areas[f]) for f, y in new.items()}, dict(
        new
    )


def series(s, wires, through=20):
    q = {f: Q(3 * i) for f, i in wires.items()}
    phi = {}
    for _ in range(through + 1):
        yield q
        q, phi = advance(s, q, phi)


def panels(s):
    a, b = [circuits(s, f) for f in SIGNALS]
    require(not np.any(a * b) and np.all((a + b) ** 2 == (a - b) ** 2), "Overlap")
    require(sum((a + b) ** 2) == 108 and sum(circuits(s, 0) ** 2) == 45, "Work")
    # A launched lower and its reversed circulation differ by sign.
    edge = s.full.index[LISTENER]

    def tap(q):
        return sum(d * q.get(f, 0) for f, d in s.full.sides[edge])

    solos = [[tap(q) for q in series(s, {j: 1})] for j in SIGNALS]
    # Verify the complete marked waveform, with or without the two tours.
    # The actual comparison is between the marked and unmarked receiver.
    pilot = [tap(q) for q in series(s, {9: 1})]
    require(any(pilot), "Blind tap")
    first = next(i for i, (x, y) in enumerate(zip(*solos, strict=True)) if x * y)
    trials = {}
    for sign in (-1, 1):
        pair = {1: 1, 289: sign}
        blank = [tap(q) for q in series(s, pair)]
        lit = [tap(q) for q in series(s, pair | {9: 1})]
        require(
            all(x - y == z for x, y, z in zip(lit, blank, pilot, strict=True)),
            "Marked pulse",
        )
        trials[sign] = blank
    denominator = trials[1][first] ** 2 - trials[-1][first] ** 2
    require(
        first == 4 and denominator == 4 * solos[0][first] * solos[1][first], "Contrast"
    )
    return dict(
        owners={str(f): [a for a, _ in rim(s, f)] for f in (0, *SIGNALS)},
        seam=list(LISTENER),
        first=first,
        field_square_contrast=str(denominator),
        solo=[str(x[first]) for x in solos],
        marked=[str(x) for x in pilot],
        added_mark_contrast=0,
        work_over_kappa={"pole": "5/4", "single": "3/2", "pair": 3},
    )


def observe(s, meta):
    path = reader.HERE / "stations.json"
    rec = json.loads(path.read_text())
    for k in ("manifest_sha256", "archive_sha256", "seed"):
        require(rec[k] == meta[k], "Release mismatch")
    out = {}
    for f in STATIONS:
        book = rec["stations"][str(f)]
        u = reader.geometry(s, f)
        require(u == book["packet"], "Different marker")
        near = [g for g, _ in reader.adjacent(s, f, u)]
        times = np.zeros((2, 6), dtype=object)
        vis = {}
        for tag, records in book["edges"]["samples"].items():
            _, factor, bound = gradient.hand(records)
            require(bound["rounding_bound"] < 1e-10, "Visibility precision")
            vis[tag] = factor
        shifts = []
        for n, pair in enumerate(
            zip(*(series(s, {j: 1}) for j in SIGNALS), strict=True)
        ):
            # The integrated seam differences through record n-1, grouped into
            # two consecutive crossings sharing a corner.
            arg = np.asarray(times + np.roll(times, -1, axis=1), float) / 18
            entry = {}
            for tag, factor in vis.items():
                phase = arg * int(tag)
                v = -VERTICES[:, 1] * factor / 12

                def inward(delta):
                    return float(v @ np.cos(delta))

                up = inward(phase[0] + phase[1])
                down = inward(phase[0] - phase[1])
                contrast = float(v @ (-2 * np.sin(phase[0]) * np.sin(phase[1])))
                require(abs(up - down - contrast) < 2e-15, "Two-phase identity")
                entry[tag] = [float(format(z, ".11g")) for z in (up, down, contrast)]
            shifts.append(entry)
            for i, q in enumerate(pair):
                for j, g in enumerate(near):
                    times[i, j] -= (q.get(f, Q(0)) - q.get(g, Q(0))) / 3
        require(all(x["0"][2] == 0 for x in shifts), "Neutral pulse")
        out[str(f)] = dict(
            packet=u,
            neighbours=near,
            first_nonzero=next(n for n, v in enumerate(shifts) if v["-3"][2]),
            inward_together_opposite_difference=shifts,
        )
    require(
        out["9"]["inward_together_opposite_difference"][10]["-3"][2] > 5e-4
        and out["9"]["inward_together_opposite_difference"][12]["-3"][2] < -4e-4,
        "Timing control",
    )
    return dict(
        stations_sha256=sha256(path.read_bytes()).hexdigest(),
        listener=panels(s),
        stations=out,
    )
