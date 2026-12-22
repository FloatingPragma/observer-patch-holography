"""Recover the visible scalar from a calibrated reference and a test beam."""

from collections import Counter

import numpy as np

from ...unison_counterflow.node import obs, Band
from ...unison_tally.meters import require
from ..ledger import audit, rows_at
from ..pressure import estimate
from . import atlas

U = 1000000


def response(taps):
    a, b, c, d = [obs(v / U) for v in taps]
    require((a * a + b * b).admits(1), "reference visibility")
    require((c * c + d * d).l <= 1, "test visibility")
    return a * c + b * d, a * d - b * c


def error(before, tap):
    E = obs(before[11] / U)
    D = obs(abs(before[16]) / U)
    rho = response(tap)[0]
    if rho.l < 0.99999 or E.l <= D.h:
        return
    return (2 * (1 - rho) * (E + D) / (E - D)).root().h


def scalar(report, tap):
    E, p = [obs(x / U) for x in report[[11, 16]]]
    a, b = response(tap)
    if E.l <= max(abs(p.l), abs(p.h)):
        return [Band(-1, 1)]
    out = []
    for s in (-1, 1):
        ratio = (E + s * p) / (E - s * p)
        d = 1 - (1 - ratio * ratio) * (a * a + b * b)
        if d.h < 0:
            continue
        L = (1 + ratio) / (1 + d.root())
        check = by_radius(E - s * p, E + s * p, a, b)
        out.append(Band(min(check.l, (a * L).l), max(check.h, (a * L).h)))
    require(out, "no beam choice")
    return out


def by_radius(f, g, a, b):
    # Independently bracket the magnitude in the original visibility equation.
    # This map on [0,1] is increasing for both assignments of beam power.
    norm = (a * a + b * b).root()

    def side(lower):
        low, high = 0.0, 1.0
        for _ in range(32):
            t = Band((low + high) * 0.5)
            residual = 2 * f * t - norm * (f + g + (f - g) * t * t)
            if residual.h < 0 if lower else residual.l <= 0:
                low = t.l
            else:
                high = t.h
        return low if lower else high

    mag = Band(side(True), side(False))
    return a * (f + g + (f - g) * mag * mag) / (2 * f)


def unpack(info, tape, name, *, axial=True):
    near = info["neighbors"]
    n = len(near)
    data = np.stack([rows_at(tape["lab"][:, i], "release") for i in range(n)], axis=1)
    r = len(data)
    marks = data[:, :, 3:6]
    contact = data[:, :, 6:84].reshape(r, n, 3, 26)
    meter = data[:, :, 102:-2].reshape(r, n, 3, 12)
    clock = data[:, :, 90:102].reshape(r, n, 3, 4)
    audit(info, tape, "release", name)
    meet = {}
    counts = Counter(atlas.clocks(near, tape["lab"], data[:, :, 0]))
    calibrated = {}
    # The pressure fit assumes only axial impulse passes between
    # partners. It does not apply to a full recoil exchange.
    for h in range(n if axial else 0):
        estimate(data[1:, h], Counter(), h, [], "release", calibrated)
        if h in calibrated:
            counts["axes"] += 1
            require(
                all(v.admits(g) for v, g in zip(calibrated[h][1], [1, 0, 0, 0])),
                "calibration",
            )
    for t, b in np.argwhere(
        (marks.sum(axis=2) == U) & (meter[:, :, :, 4].sum(axis=2) == U)
    ):
        if t < 2:
            continue
        x, y = int(marks[t, b].argmax()), int(meter[t, b, :, 4].argmax())
        last, now, post = contact[t - 1, b, x], contact[t, b, x], contact[t, b, y]
        if (
            last[10] != U
            or post[10] != U
            or now[0] != U
            or post[0] != U
            or now[9]
            or post[9]
        ):
            continue
        if min(last[8], U - last[8], post[8], U - post[8], -now[2], post[2]) < 10:
            continue
        if abs(now[1] + post[1] - U) > 1:
            continue
        meet[t, b] = x, y
    return data, marks, contact, meter, clock, meet, calibrated, counts
