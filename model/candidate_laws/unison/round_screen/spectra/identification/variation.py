"""What optical variation could recover the interval-clock interpretation?"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from . import archive, flight


def minimum_ratio(n, last, panel):
    """Necessary lower bound on longest over shortest optical increment."""
    lower = panel["middle"]["lower"]
    upper = max(panel[wing]["upper"] for wing in ("left", "right"))
    if last <= 5*n:
        raise ValueError("use a longer marker window")

    def slack(ratio):
        numerator = 1+np.cos(n*np.pi/(2*last))
        denominator = 1+np.cos(4.5*n*np.pi/(last*ratio))
        return ratio*upper*denominator-lower*numerator

    if slack(1.) >= 0:
        return 1.
    # Beyond 9 we no longer have a wing outside the whole middle.
    if slack(9.) <= 0:
        return 9.
    return float(brentq(slack, 1., 9.))


def drift(difference):
    """Estimate a separate drift multiplier at every matched write."""
    start, rate, close, _ = np.moveaxis(difference, -1, 0)
    change = close-start
    strength = np.linalg.norm(rate, axis=1)
    if np.any(strength == 0):
        raise ValueError("unexcited drift")
    gain = np.sum(change*rate, axis=1)/strength**2
    error = np.linalg.norm(change-rate*gain[:, None], axis=1)/strength
    return dict(amin=float(gain.min()), amax=float(gain.max()),
                weak=float(strength.min()), error=float(error.max()))


def required(n, entry):
    return {name: [minimum_ratio(n, marker["last"], entry[axis]) for axis in ("even", "odd")]
            for name, marker in entry["markers"].items() if "upper" in marker}


def compare(root, level, seed):
    faces, bundle, signs, info = flight.delivery(root, level, seed)
    names, tape, _, hands, other = archive.reports(root, level, seed)
    if faces != names or not np.array_equal(signs, hands):
        raise ValueError("unmatched launch and quiet preparation")
    n = 2**level
    cap = 10*n+1
    if len(bundle) < cap:
        raise ValueError("missing private hand window")
    fitted = drift(bundle[:cap]-tape["rate"][:cap])
    readings = flight.assess(level, faces, bundle, signs)
    return dict(**info, quiet=other, **fitted, require=required(n, readings))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    readings = [compare(args.archive, l, s) for l, s in archive.RUNS if l in (3, 4)]
    args.output.write_text(json.dumps(readings, indent=2, allow_nan=False)+"\n", encoding="utf-8")
