"""Infer a one-sign price before opening any opposite-stock records."""

import argparse
import json
from math import cos, sin, sqrt

import numpy as np

from ...read import Unresolved, intersects
from .. import Q, T, bench, reader
from . import read, returns as det

EDGE = .5/det.GRID + bench.WIDTH
TOL = 2e-8
SIGNS = np.array([-1, 1])


def clusters(data, offers):
    counts = [data["idle"], data["nonreturn"]]
    indices = []
    for row in data["returns"]:
        if len(row) != 2 or type(row[0]) is not int or not 0 < row[0] <= 2*det.GRID:
            raise ValueError("Malformed return bin")
        if row[1] <= 0 or (indices and row[0] <= indices[-1]):
            raise ValueError("Missing or repeated return")
        indices.append(row[0])
        counts.append(row[1])
    if (any(type(i) is not int or i < 0 for i in counts) or sum(counts) != det.REPEATS
            or len(data["refused"]) != offers
            or any(type(i) is not int or i < 0 for i in data["refused"])):
        raise ValueError("Inconsistent attempts")
    clusters = []
    for k in indices:
        if not clusters or k > clusters[-1][-1]+1:
            clusters.append([])
        clusters[-1].append(k)
    spans = []
    for row in clusters:
        if len(row) > 2:
            raise Unresolved("Unresolved cluster")
        spans.append(np.array([row[-1], row[0]])/det.GRID+SIGNS*EDGE)
    return spans, read.frequency(sum(counts[2:]), det.REPEATS)


def taps(data, offers):
    balance = read.counts(data["balance"], (3,))
    if max(balance) > det.REPEATS:
        raise ValueError("Impossible work counts")
    bank, visitor, paid = 514*balance/det.REPEATS-2
    if abs(bank+visitor-paid) > 3*514*sqrt(read.LOG/(2*det.REPEATS)):
        raise Unresolved("Visitor balance fails")
    return clusters(data, offers)


def single(data, label):
    motion, rate = taps(data[label], 1)
    blocked, none = taps(data[label+"_blocked"], 2)
    restored, other = taps(data[label+"_other"], 2)
    if len(motion) != 1 or len(restored) != 1:
        raise Unresolved("No isolated one-sign return")
    test = (not blocked and none[1] < rate[0] and intersects(rate, other)
            and intersects(motion[0], restored[0]))
    return motion[0]+SIGNS*TOL, bool(test)


def doubled(one, two):
    """The ratio of squared kinetic terms is a weighted mean of 4 cos²."""
    if one[0] <= 0 or two[0] <= one[1]:
        raise Unresolved("No ordered positive returns")
    ratio = np.array([4*cos(Q)**2, 4.])
    denom = 2*(ratio*one-two[::-1])
    numerator = two**2-ratio[::-1]*one[::-1]**2
    if denom[0] <= 0 or numerator[0] <= 0:
        raise Unresolved("No positive mass from doubled pitch")
    return numerator/denom[::-1]


def fit(data):
    a, first = single(data, "x")
    b, second = single(data, "xx")
    m = doubled(a, b)
    return dict(rest=m, expected_pair=2*m, expected_moving=2*m+b,
                controls=[first, second], kinetic=a*(a+2*m))


def verify(data, survey):
    out = fit(data)
    other, third = single(data, "y")
    twice, fourth = single(data, "yy")
    pair, _ = taps(data["annihilation"], 2)
    moving, _ = taps(data["opposite"], 2)
    blank, max_dark = taps(data["blank"], 0)
    if len(pair) != 1 or len(moving) != 2:
        raise Unresolved("Unresolved opposite-stock returns")
    y = doubled(other, twice)
    out.update(y=y, axes=bool(intersects(y, out["rest"])),
               pair=pair[0], moving=moving[-1], dark=max_dark,
               pair_pass=bool(intersects(out["expected_pair"], pair[0])),
               moving_pass=bool(intersects(out["expected_moving"], moving[-1])),
               control_pass=all(out["controls"]+[third, fourth]) and not blank)
    # Only now open the independent colour survey.
    frame = reader.geometry(survey)
    i, j = frame["shift"]
    d = frame["period"]
    normal = np.sin(Q*np.array([i, j])/d)**2
    kx, ky = out["kinetic"]/T**2, other*(other+2*out["rest"])/T**2
    if normal[0] <= normal[1]:
        raise Unresolved("Need independent normal projections in descending order")
    axial2 = (kx-ky[::-1])/(normal[0]-normal[1])
    surface2 = (ky-normal[1]*axial2[::-1])/sin(Q)**2
    if min(axial2[0], surface2[0]) <= 0:
        raise Unresolved("No resolved normal speed")
    out.update(normal=np.sqrt(axial2), lateral=np.sqrt(surface2),
               isotropic=bool(intersects(np.sqrt(axial2), np.sqrt(surface2), frame["speed"])))
    return out


def run(seed=det.SEED, raw=False):
    rng = np.random.default_rng(seed)
    panels = {}
    ordinary = bench.Array()
    for name, array, change in (
        ("common", ordinary, "common"),
        ("weaker", bench.Array(coupling=.75), "common"),
        ("fee", bench.Array(fee=-.055), "common"),
        ("slow", ordinary, "slow"),
    ):
        panel = {}
        for bank, side in (("L", 1), ("R", -1)):
            data = det.records(array, change, side, rng)
            survey = bench.survey(array, rng)
            report = verify(data, survey)
            panel[bank] = dict(data=data, survey=survey, report=report) if raw else report
        panels[name] = panel
    return panels


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    print(json.dumps(run(raw=parser.parse_args().raw), default=np.ndarray.tolist,
                     indent=2, allow_nan=False))
