"""Bound a separability test directly from reports. No wave, ground or source inputs."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ERR = F(1, 10**6)
CAL = F(1, 10**9)


def q(v):
    return F(str(v))


def bound(r, comm):
    p = q(r["p1"])
    a, b, c, x = map(q, r["stay_square"])
    u, v, _, w = map(q, r["x"])
    i, j, _, k = map(q, r["y"])
    re = (w - (j - i) / 2) / 2
    im = (k + (v - u) / 2) / 2
    lo = max(abs(re) - ERR, 0) ** 2 + max(abs(im) - ERR, 0) ** 2
    hi = (abs(re) + ERR) ** 2 + (abs(im) + ERR) ** 2
    n = (a + b) / 2 - c + x
    upper = n + 3 * ERR - (1 - p - ERR) * comm[0]
    lower = max(0, n - 3 * ERR - (1 - p + ERR) * comm[1])
    if not ERR < p < 1 - ERR or upper < 0:
        raise ValueError("inconsistent population or conditional noise")
    return [lo - (p + ERR) * upper, hi - (p - ERR) * lower]


def compare(d):
    a, b = map(q, d["reader"]["increments"])
    scale = q(d["scale"])
    error = q(d["scale_error"])
    if not a < 0 or not 0 < error < scale:
        raise ValueError("calibration")
    bracket = -F(7, 5) * a + b / 2
    comm = [
        (bracket - 2 * CAL) / (scale + error),
        (bracket + 2 * CAL) / (scale - error),
    ]
    if comm[0] <= 0:
        raise ValueError("bracket")

    def interval(v):
        return [
            (t * 10**9).__floor__() / 10**9
            if i == 0
            else (t * 10**9).__ceil__() / 10**9
            for i, t in enumerate(v)
        ]

    bounds = {
        s: {n: interval(bound(r, comm)) for n, r in bank.items()}
        for s, bank in d["banks"].items()
    }
    return dict(
        manifest_sha256=d["manifest_sha256"],
        release=d["release"],
        source=d["source"],
        receiver=d["reader"]["pair"],
        error=float(ERR),
        increment_error=float(CAL),
        commutator=interval(comm),
        bounds=bounds,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = compare(json.loads((HERE / "readings.json").read_text()))
    path = HERE / "comparison.json"
    if parser.parse_args().write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(path.read_text())
