"""Replay all twenty delivered no-pulse records and score withheld rates."""

import argparse
import json
from pathlib import Path

import numpy as np

from .archive import PULSE, QUIET, RUNS, reports
from .clock import calibrate, compare
from .response import fit, score


def calibration(root, level, seed):
    faces, tape, flux, hands, source = reports(root, level, seed)
    local = fit(faces, tape, flux)
    common = fit(faces, tape, flux, common=True)
    coef = local.slope.data.reshape(-1, 2)
    return local, common, dict(
        level=level, calibration=source, hand=calibrate(hands), gain=local.gain, pin=local.pin,
        opposite_signs=int(np.sum(coef[:, 0] * coef[:, 1] < 0)),
        sides=len(coef), common_gain=common.gain, common_slope=float(common.slope.data[0]),
        tests=[])


def evaluate(root, level, seed, local, common, hand):
    faces, tape, flux, hands, source = reports(root, level, seed)
    return dict(**source, clock=compare(faces, local, tape, hands, hand),
                scores=[score(local, common, faces, tape, flux, h) for h in (1, 8, 32)])


def run(root):
    levels = []
    for level in sorted({level for level, seed in RUNS}):
        first, *held = [s for l, s in RUNS if l == level]
        local, common, panel = calibration(root, level, first)
        for seed in held:
            panel["tests"].append(evaluate(root, level, seed, local, common, panel["hand"]))
        levels.append(panel)
    return dict(law="Unison Arc", release=PULSE, unforced=QUIET, levels=levels)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.archive), indent=2, allow_nan=False)
                           + "\n", encoding="utf-8")
