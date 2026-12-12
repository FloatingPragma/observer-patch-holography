"""Reconstruct three cap readings and follow one correlation to the probe."""

import argparse
from fractions import Fraction as Q
import json

import numpy as np

from .charge import enclosure
from .pulses import HERE, survey, covariance, require
from .release import observe
from .receiver import read

COLUMNS = ("pole", "single", "difference")


def rank_witness(bounds):
    """Rational left inverse test against the entire two-moment class."""
    vals = [[[Q(str(x)) for x in row["bounds"][k]] for k in COLUMNS] for row in bounds]
    centre = [[(a + b) / 2 for a, b in line] for line in vals]
    width = max((b - a) / 2 for row in vals for a, b in row)
    # Propose in floating point and validate using rational arithmetic.
    inv = np.linalg.inv(np.array(centre, float))
    d = [[Q(round(float(x) * 10**5), 10**5) for x in row] for row in inv]
    norm = max(sum(map(abs, row)) for row in d)
    residual = max(
        sum(
            abs(int(i == j) - sum(d[i][k] * centre[k][j] for k in range(3)))
            for j in range(3)
        )
        for i in range(3)
    )
    extra = Q(6, 1000)
    cost = residual + 3 * (width + extra) * norm
    require(cost < 1, "No rank certificate")
    rise = vals[1][2][0] - vals[0][2][1]
    require(rise > Q(356, 1000) and vals[0][2][0] > 0, "No mass separation")
    return dict(
        inverse=[[str(x) for x in row] for row in d],
        centre=[[str(x) for x in row] for row in centre],
        norm=str(norm),
        residual=str(residual),
        half_width=str(width),
        extra_per_entry=str(extra),
        upper=str(cost),
        rise_lower=str(rise),
    )


def measure():
    s, meta = survey()
    labels, X, P, rec = covariance(s)
    caps = [enclosure(X[:n, :n], P[:n, :n], labels[:n]) for n in (16, 31, 51)]
    tours = observe(s, meta)
    return dict(
        **meta,
        **rec,
        labels=labels,
        caps=caps,
        witness=rank_witness(caps),
        transfers=tours,
        receiver=read(s, labels, X, P, caps, tours),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    a = parser.parse_args()
    data = json.dumps(measure(), indent=2, allow_nan=False) + "\n"
    if a.verify:
        require(data == (HERE / "readings.json").read_text(), "Changed receipt")
        print(
            "Verified pulse histories, cap intervals, mass test and independent release forecasts."
        )
    else:
        print(data, end="")
