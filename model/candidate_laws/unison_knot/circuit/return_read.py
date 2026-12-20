"""Predict a reset hand at 6 without using its measured signs to calibrate the drive."""

import json
from math import sqrt, pi
import numpy as np

from ...unison_reply import packet
from .. import predict
from . import compare, detour, returning as run


def probability(m):
    # Axial and transverse parts of the first triplet coordinate
    # have weights u and 1-u. The doublet has frequency R.
    u = 1 / (1 + ((1 + sqrt(5)) / 2) ** 2)
    t = u + (1 - u) * np.exp(-1j * pi / 6)
    b = np.exp(-1j * pi * (3 + sqrt(5)) / 12)
    return float(abs(t * np.exp(5j * m / 18) + b) ** 2 / 4)


def audit(arm, long):
    i, t, h = arm
    path = detour.LONG if long else detour.SHORT
    result, (f, g, _, _) = compare.trace(arm, path, False)
    compare.equal(f[22], int(long))
    goal = np.zeros(30)
    goal[[11, 15, 22]] = [-1, 1, -1]
    compare.equal(g, goal)
    compare.equal(t["lab"][1, 0, 0], 6)
    compare.equal(t["lab"][1, 6, 0], 0)
    compare.equal(np.flatnonzero(h[1]), [6, 12, 13, 17])
    compare.equal(abs((t["lo"][1] - t["hi"][1]) / sqrt(12)), 2 * pi)
    compare.equal(t["view"][1, 6], predict.native(6))
    # At the first appointment 0 loses its reset hand. It reaches 6,
    # whose other two contacts have no transfer or joint sign.
    x = predict._tick() @ predict.native(0)
    x *= np.exp(1j * f[22] * np.array([1 / 9] * 3 + [-1 / 6] * 2))
    compare.equal(abs(np.vdot(t["view"][1, 6], x)) ** 2, probability(f[22]))
    compare.equal(result["total"], (8 + 2 * int(long)) / 12)
    return float((t["lo"][1, 22] + t["hi"][1, 22]) / 2), int(h[1, 6] > 0)


def infer(meters):
    """Only the second opening average from 0 and 6 in each run enters."""
    if len(meters) != run.N or not np.isfinite(meters).all():
        raise ValueError("meters")
    m = float(np.mean(meters))
    width = 3 * sqrt(3 / len(meters))
    if m - width < -0.75 or m + width > 1.75:
        raise ValueError("off branch")
    return dict(
        mean=m,
        work=1 / 12 - m / 6,
        work_se=width / 18,
        forecast=probability(m),
        interval=[probability(m + width), probability(m - width)],
    )


def report():
    rows = json.loads(run.BOOK.read_bytes())["cases"]
    data = {x: [] for x in detour.ARMS}
    bands = {x: [0.0, 1.0] for x in detour.ARMS}
    for label, arm in run.load():
        name, key = label.split("-")
        k = int(key)
        probe = rows[label]["probe"]
        m, out = audit(arm, name == "long")
        if k < run.N:
            if probe is not None or k != len(data[name]):
                raise ValueError("sample")
            data[name].append([m, out])
        else:
            band = bands[name]
            if probe != sum(band) / 2:
                raise ValueError("bisection")
            band[1 - out] = probe
    a, b = (np.array(data[x]) for x in detour.ARMS)
    results = {}
    for f, (name, array) in enumerate(zip(detour.ARMS, (a, b), strict=True)):
        pred = infer(array[:, 0])
        p = probability(f)
        band = bands[name]
        results[name] = dict(
            plus=int(array[:, 1].sum()),
            n=len(array),
            threshold=band,
            ideal=p,
            from_earlier_meters=pred,
            work_agrees=abs(pred["work"] - (1 / 12 - f / 6)) <= 3 * pred["work_se"],
            bracket_agrees=band[0] - 1e-10 <= p <= band[1] + 1e-10,
            inside=bool(
                pred["interval"][0] <= band[0] <= band[1] <= pred["interval"][1]
            ),
            with_allowance=bool(
                pred["interval"][0] - 0.001
                <= band[0]
                <= band[1]
                <= pred["interval"][1] + 0.001
            ),
        )
    drop = a[:, 1] - b[:, 1]
    avg = float(drop.mean())
    se = float(drop.std(ddof=1) / sqrt(len(drop)))
    difference = float(np.mean(a[:, 0] - b[:, 0])) / 6
    uncertainty = sqrt(6 / len(a)) / 6
    left, right = (results[name]["from_earlier_meters"] for name in detour.ARMS)
    return dict(
        meter_prediction=left["forecast"] - right["forecast"],
        meter_interval=[
            left["interval"][0] - right["interval"][1],
            left["interval"][1] - right["interval"][0],
        ],
        discordant=[int((drop > 0).sum()), int((drop < 0).sum())],
        independent_se=float(
            sqrt((a[:, 1].var(ddof=1) + b[:, 1].var(ddof=1)) / len(a))
        ),
        receipt=packet.digest(run.BOOK),
        settlements=len(rows),
        routes=results,
        predicted_drop=probability(0) - probability(1),
        measured_drop=avg,
        paired_se=se,
        resolved=avg > 3 * se,
        drop_agrees=abs(avg - probability(0) + probability(1)) <= 3 * se,
        whole_work_difference=1 / 3 + difference,
        work_se=uncertainty,
        whole_agrees=abs(difference + 1 / 6) <= 3 * uncertainty,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
