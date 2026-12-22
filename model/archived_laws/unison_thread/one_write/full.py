"""Retain the circulation and allow the central angle to vary around the circle."""

from math import pi, log, sqrt
from pathlib import Path
import sys
import json

import numpy as np
from scipy.stats import chi2

from . import scale, settle as s, outcomes, ordinary as o, read
from ...unison_spindle import spacing as model


def estimate(info, tape, trip):
    mesh, gain, pulse, force, winding = scale.calibrated(info, tape)
    j, ref = scale.independent(info, tape)
    np.testing.assert_array_equal(j, gain)
    grid = np.linspace(0, model.LIMIT, model.COUNT + 1)
    blocks = list(model.curves(mesh, pulse, force, winding, tape["rate"][1], grid))
    index = 144
    if abs(grid[index] - 1 / 9) > 1e-14:
        raise ValueError("lost reference")
    for size, harmonic, _, trace, _ in blocks:
        i = 0 if size == 3 else 2
        expected = ref[:, i] + 1j * ref[:, i + 1]
        np.testing.assert_allclose(
            trace[index] * np.exp(1j * harmonic / 18), expected, rtol=0, atol=1e-10
        )
    rows = {}
    for tag, keep in (("zero", winding == 0), ("full", np.ones(mesh.corners, bool))):
        values, angles, cp, ca = model.likelihood(blocks, keep, model.PHASES)
        loss = model.loss(blocks, keep, index, 1 / 18)
        nom = 0.5 * (
            sum(np.sum(abs(y[keep]) ** 2) for _, _, y, _, _ in blocks) / 3 - loss
        )
        allowance = (
            cp * grid[1] ** 2 + ca * (2 * pi / model.PHASES) ** 2
        ) / 8 + model.MARGIN
        diff = nom - np.maximum(values[:-1], values[1:]) - allowance
        alive = np.flatnonzero(diff <= log(1600))
        lo, hi = grid[alive[0]], grid[alive[-1] + 1]
        if not lo <= 1 / 9 <= hi:
            raise ValueError("reference lost")
        for pos in set(
            (0, len(grid) - 1, index, int(np.argmax(values)), int(alive[-1]) + 1)
        ):
            angle = angles[pos] * 2 * pi / model.PHASES
            direct = model.loss(blocks, keep, pos, angle)
            if abs((loss - direct) / 2 - (values[pos] - nom)) > 1e-8:
                raise ArithmeticError("profile mismatch")
        w = sqrt(3 * sqrt(3) * mesh.n / (16 * pi) * 2 / (9 * hi)) - 1e-8
        rows[tag] = dict(
            corners=int(keep.sum()),
            interval=[float(lo), float(hi)],
            reference_chi2=float(loss),
            upper_tail=float(chi2.sf(loss, 4 * keep.sum())),
            allowance=float(allowance),
            W=w,
            flat_round=2 * w * trip["chord"],
            span=trip["span"],
        )
    return rows


def report(root):
    cases = outcomes.manifest(root, "ordinary.json")["cases"]
    scores = json.loads((s.HERE / "selection.json").read_bytes())
    rows = {}
    for key, case in cases.items():
        trip = scores["cases"][key]["selected"]
        sample = o.load(root, key, case)
        info, tape, _, _ = read.delivered(sample, trip["anchor"])
        rows[key] = estimate(info, tape, trip)
    return rows


if __name__ == "__main__":
    print(json.dumps(report(Path(sys.argv[1])), indent=1, allow_nan=False))
