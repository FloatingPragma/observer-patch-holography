"""Charge-only witnesses for the determinant of the local motion."""

import numpy as np

from .. import angular, motion
from ..electric_turn import echo, rotation
from .path import Line


def reference(angle, *, longer=False, paid=True, copied=False):
    """A fixed inventory of two. Interfere 110 and 101 with a shared left spectator."""
    line = Line(3, 2)
    u = line.rotate(1, np.pi/4, paid=paid)
    v = line.rotate(0, angle, paid=paid, longer=longer)
    read = line.rotate(1, -np.pi/4, paid=paid)
    if copied:
        return abs(read @ v)**2 @ abs(u[:, 0])**2
    return abs(read @ v @ u[:, 0])**2


def splitter(line, longer=False, matched=True):
    """Interleave the two banks, mix neighbours on both tags and restore order."""
    route = line.rotate(1, np.pi/2, longer=longer)
    # Routing input 2 to lane 1 introduces a minus on that single path.
    # Reverse the angle of the first splitter so both tag matrices agree.
    first = line.rotate(0, -np.pi/4 if matched else np.pi/4)
    second = line.rotate(2, np.pi/4)
    return line.rotate(1, -np.pi/2, longer=longer) @ second @ first @ route


def outputs(first, second, mixer):
    # 01, 02, 03, 12, 13, 23 in increasing order. Include all rejected filters.
    incoming = np.zeros((6, 4), complex)
    incoming[1:5] = np.kron(first, second)/2
    destination = np.sum(abs(mixer @ incoming)**2, axis=1)
    return np.array([destination[0]+destination[5], sum(destination[1:5]),
                     1-sum(destination)])


def compare(ports, h, rng):
    """Build three filter pairs from the calibrated spatial transfers."""
    cal = rotation.tune(ports, rng)
    error = rotation.bound(ports, cal)
    k = cal["transform"]
    maps = []
    for a in k.T:
        length = np.linalg.norm(a)
        drive = a/length
        matrix = rotation.slope(ports, h, drive)
        s = np.linalg.norm(matrix)/np.sqrt(2)
        if abs(length*s-1) > error["amplitude"]:
            raise ValueError("Neutral prediction missed the spatial transfer")
        factor = echo.corrected(echo.match(1/length)*s)
        maps.append(factor/abs(factor)*matrix/s)
    expected = np.kron(np.array([[1., -1.], [1., 1.]])/np.sqrt(2), np.eye(2))
    for longer in (False, True):
        np.testing.assert_allclose(splitter(Line(4, 1), longer), expected, atol=1e-13, rtol=0)
    baseline = splitter(Line(4, 2))
    unmatched = splitter(Line(4, 2), matched=False)
    control = splitter(Line(4, 2), longer=True)
    reports = {}
    for i, name in enumerate(("X", "Y", "Z")):
        a, b = maps[i], maps[(i+1) % 3]
        tags = angular.filters(a.conj().T @ b)
        result = {}
        for tag, sign in zip(tags, ("equal", "opposite")):
            for gate, mode in ((baseline, "short"), (control, "long"), (unmatched, "unmatched")):
                p = outputs(tags[0], tag, gate)
                result[mode+"_"+sign] = dict(rates=p, counts=rng.multinomial(motion.COPIES, p))
        reports[name] = result
    return dict(axes=reports, calibration=cal, bound=error,
                reference={key: reference(np.pi/3, **options) for key, options in (
                    ("short", {}), ("long", dict(longer=True)), ("copy", dict(copied=True)),
                    ("unpaid", dict(paid=False)))})


def verify(result):
    if 4*result["bound"]["omitted"] > 1e-6:
        raise ValueError("Unresolved spectator leakage")
    for row in result["axes"].values():
        for trial in row.values():
            if max(abs(trial["counts"]/motion.COPIES-trial["rates"])) > motion.pad():
                raise ValueError("Charge rates outside the sampling allowance")
        if row["short_equal"]["rates"][0] > 1e-6 or abs(row["short_opposite"]["rates"][0]-.125) > 1e-6:
            raise ValueError("Check exchange of the spatially selected charges")
    for axis in ("Y", "Z"):
        row = result["axes"][axis]
        if min(row[mode+"_equal"]["rates"][0] for mode in ("long", "unmatched")) < .12:
            raise ValueError("Check the altered and uncalibrated controls")
