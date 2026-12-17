"""Reconstruct spatial coordinates, signed motion and reserved comparisons.

Use only the first mark in the middle ring of either array for the fit.
Two held rings, all three later marks, and every off-plane combination
are reserved. No launch coordinates or launch phases enter the inverse.
"""

import json

import numpy as np
from scipy.spatial.distance import pdist

from . import seam_window as win
from .outer_check import read
from .registration import HERE, digest

BASE = slice(6, 12)
WIDTH = 1
AMP = np.array(win.WIDTHS, float)


def unpack(row, digits):
    return (np.array(row) @ np.array([1, 1j])) / digits


def decode(values):
    a, b = values[..., 0, :], values[..., 1, :]
    return (b - 4 * a) / (2 * np.sqrt(2)), np.sqrt(3) / 2 * (b - 2 * a)


def coordinates(pilots):
    # The last three names are the common anchors. Calibrated equal-time
    # readings alone fix the planar coordinates by trilateration.
    if not (np.all(pilots.real > np.exp(-1)) and np.max(abs(pilots.imag)) < 1e-7):
        raise ValueError("bad equal-mark pilot")
    d = (1 + np.log(pilots.real)) ** -2 - 1
    if abs(d - d.T).max() > 1e-7 or np.max(abs(np.diag(d))) > 1e-7:
        raise ValueError("mismatched events")
    a, b, c = d[-3:]
    u = np.sqrt(a[-2])
    if u < 0.1:
        raise ValueError("coincident beacons")
    x = (a - b + u * u) / (2 * u)
    v = np.sqrt(a[-1] - x[-1] ** 2)
    if not v > 0.1:
        raise ValueError("flat triangle")
    y = (a - c + a[-1] - 2 * x * x[-1]) / (2 * v)
    xy = np.column_stack([x, y])
    delta = np.linalg.norm(xy[:, None, :] - xy[None, :, :], axis=2) - np.sqrt(
        np.maximum(d, 0)
    )
    return xy[:-3], np.max(abs(delta))


def pilot(data, digits):
    blank = unpack(data["blank"], digits)
    norms = -np.log(abs(blank[0]))
    if abs(np.exp(-2 * norms) - abs(blank[1])).max() > 2e-7:
        raise ValueError("inconsistent vacuum visibility")
    ref = norms[1]
    correction = (
        np.sqrt(2 * AMP) / (0.5 + AMP)
        - np.log(unpack(data["echo"], digits)).real
        - (norms + ref) / 2
    )
    sites, miss = coordinates(unpack(data["ranges"], digits))
    marks = np.array(data["marks"])
    times = 1 / (1 + np.log(unpack(data["clock"], digits)))
    if times[0].imag <= 0 or np.any(np.diff(marks) <= 0):
        raise ValueError("reversed clock")
    ages = (marks - marks[0]) * (times[0].imag / (marks[1] - marks[0]))
    _, side = decode((unpack(data["orientation"], digits) / blank[:, 1])[:, None])
    if abs(side[0].imag) < 0.1:
        raise ValueError("missing signed pilot")
    return blank, ref, correction, sites, miss, ages, times, np.sign(side[0].imag)


def locate(a, b, ref, sites):
    # A=c K², B=2 c w K⁴. Invert |w/c|²=|w|²(1+2|w|²).
    x = a[:, BASE, 0, WIDTH]
    y = b[:, BASE, 0, WIDTH]
    ratio = y / (2 * x * x)
    u = 2 * abs(ratio) ** 2 / (1 + np.sqrt(1 + 8 * abs(ratio) ** 2))
    amp = 1 / np.sqrt(1 + 2 * u)
    w = ratio * amp
    if np.max(abs(w - w.mean(axis=1)[:, None])) > 1e-5:
        raise ValueError("different relative fourth phases")
    raw = np.sqrt(ref * x / amp)
    if abs(raw.imag).max() > 1e-6 or np.min(raw.real) < 0.25:
        raise ValueError("inconsistent launch mark")
    d = (1 + raw.real - ref) ** -2 - 1
    # Difference of squared distances removes the common quadratic term.
    anchors = sites[BASE]
    constant = (anchors * anchors).sum(axis=1)
    m = 2 * (anchors - anchors.mean(axis=0))
    rhs = constant - d
    pos = np.linalg.lstsq(m, (rhs - rhs.mean(axis=1)[:, None]).T, rcond=None)[0].T
    return (
        pos,
        w.mean(axis=1),
        np.max(abs(np.sum((pos[:, None] - anchors) ** 2, axis=2) - d)),
    )


def centres(p, w, ages):
    flow = w / (1 + abs(w) ** 2)
    z = flow.real[:, None] + ages * flow.imag[:, None]
    return np.concatenate(
        [np.broadcast_to(p[:, None], (*z.shape, 2)), z[..., None]], axis=-1
    ), flow.imag


def responses(a, b, ref, correction):
    # Subtract the equal-site calibration in the first contraction,
    # before assembling either power. The phase root is fixed by the
    # coincident pilot and continuity in this finite range.
    r2 = abs(b / (2 * a**2)) ** 2
    norm = 1 / np.sqrt(1 + 4 * r2 / (1 + np.sqrt(1 + 8 * r2)))
    measured = np.sqrt(a / norm)
    if measured.real.min() < 0.08:
        raise ValueError("ambiguous square root")
    gain = np.sqrt(ref) + correction / measured
    return a * gain**2, b * gain**4


def report(data, digits, h):
    blank, ref, dc, sites, miss, ages, clock, sign = pilot(data, digits)
    a, b = decode(unpack(data["cases"], digits) / blank)
    b *= sign
    p, w, residual = locate(a, b, ref, sites)
    points, v = centres(p, w, ages)
    amp = 1 / np.sqrt(1 + 2 * abs(w) ** 2)
    aa, bb = responses(a, b, ref, dc)
    # Predict all four widths at all three rings, preserving the
    # distinct angular locations for off-centre trials.
    dist = ((p[:, None, :] - sites[None, :, :]) ** 2).sum(axis=2)
    ss = (0.5 + AMP + 1j * ages[:, None]) ** 2
    first = 2 * AMP / (ss + dist[:, :, None, None])
    pred_a = amp[:, None, None, None] * first
    pred_b = 2 * (amp * w)[:, None, None, None] * first**2
    # The spare sites include a whole ring on either side. Use all
    # settings to synthesize the scalar reading at common signed depth.
    weights = np.array([win.weights(h, n, True) for n in (2, 4)]) / win.SCALE

    def off(x, y):
        def combine(data, c):
            ring = data.reshape(len(data), 3, 6, len(ages), 4).mean(axis=2)
            return np.einsum("nijk,ik->nj", ring, c.reshape(3, 4))

        return combine(x, weights[0]) + combine(y, weights[1])

    s = (1 + 1j * ages) ** 2 + np.sum(p * p, axis=1)[:, None] + 0.25
    pred = amp[:, None] / s + (amp * w)[:, None] / s**2
    reverse = amp[:, None] / s - (amp * w)[:, None] / s**2
    got = off(aa, bb)
    diff = abs(got - pred)
    no_dc = off(a, b)
    ng = abs(got - reverse)
    table = {
        "pilot_range_error": miss,
        "fit_square_error": residual,
        "clock_marks": ages.tolist(),
        "clock_checks": clock.imag.tolist(),
        "clock_drift": max(abs(ages[1:] - clock.imag)),
        "relative_phase_readings": 6 * len(p),
        "spare_complex": 2 * (aa.size - 6 * len(p)),
        "spare_square_max": abs(aa - pred_a).max(),
        "spare_fourth_max": abs(bb - pred_b).max(),
        "offplane_complex": int(diff.size),
        "held_max": diff.max(),
        "later_max": diff[:, 1:].max(),
        "later": int(diff[:, 1:].size),
        "uncorrected_max": abs(no_dc - pred).max(),
        "reversed_max": ng.max(),
        "reversed_above_tenth": int((ng > 0.1).any(axis=1).sum()),
    }
    return table, points, v, w, pred, got


def make():
    raw = read("seam_pulses")
    assert raw["word_plan"] == digest(HERE / "seam_words.json")
    assert raw["signed_digits"] == raw["digits"] * raw["scale"]
    assert raw["apparatus"] == digest(HERE / "seam_window.json")
    homes = {k: report(d, raw["digits"], k) for k, d in raw["homes"].items()}
    _, p, u, w, _, gl = homes["L"]
    _, q, v, y, _, gr = homes["R"]
    return {
        "input": digest(HERE / "seam_pulses.json"),
        "homes": {k: v[0] for k, v in homes.items()},
        "centres": p.shape[0] * p.shape[1],
        "centre_gap": np.max(np.linalg.norm(p - q, axis=-1)),
        "velocity_gap": abs(u - v).max(),
        "gap_w": abs(w - y).max(),
        "ranges": len(pdist(p[:, 0])) * len(p[0]),
        "distance_gap": max(
            abs(pdist(x) - pdist(z)).max()
            for x, z in zip(p.transpose(1, 0, 2), q.transpose(1, 0, 2), strict=True)
        ),
        "bulk_gap": abs(gl - gr).max(),
        "estimates": {
            k: {
                "positions": x[1].round(8).tolist(),
                "normal_velocity": x[2].round(8).tolist(),
                "bias": np.stack([x[3].real, x[3].imag], axis=1).round(8).tolist(),
            }
            for k, x in homes.items()
        },
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
