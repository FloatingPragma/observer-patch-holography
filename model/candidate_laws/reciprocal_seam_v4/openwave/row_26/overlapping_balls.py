"""Can two overlapping centres interpret both transfer and action literally?"""

from fractions import Fraction as F
import json
from math import pi, sqrt
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq

from ... import source
from . import live_source, live_prompt

OUT = Path(__file__).with_suffix(".json")


def inputs():
    data = json.loads(live_prompt.OUT.read_bytes())
    readings = json.loads(live_source.OUT.read_bytes())
    assert data["paths"] == [p["holders"] for p in readings["paths"]]
    repeated = []
    for name in ("reference", "one_percent", "uniform"):
        r = {v for first in readings["trials"][name]["repeats"] for v in first}
        (only,) = r
        repeated.append(F(only, readings["unit"]))
    assert abs(100 * repeated[1] - 99 * repeated[0] - repeated[2]) < F(1, 10**8)
    a, b = zip(
        *(pair["launch_before_contact"][:2] for pair in data["comparisons"]),
        strict=True,
    )
    assert len(set(a)) == len(set(b)) == 1 and len(a) == 6
    ca, cb = F(a[0], data["unit"]), F(b[0], data["unit"])
    # Include the tiny receipt rounding on top of the frequency budget.
    err = F(".000300000001")
    assert (
        F(".147")
        < (cb - err) / (ca + err) - 1
        < (cb + err) / (ca - err) - 1
        < F(".154")
    )
    assert F(314159, 50000) * (repeated[0] - repeated[2] - F(".000200001")) > F(".1304")
    return float(cb / ca - 1), 2 * pi * float(repeated[0] - repeated[2])


def ratio_limit():
    lo = F(".147")
    hi = F(".154")
    d = hi / (1 + hi)
    small = hi / 100
    cap = (1 + lo / 100) / (1 + lo) * (1 + d**2 / (3 * (1 - d))) * (1 + 4 * small)
    assert cap < F(".88452")
    return cap


def volume_integral(z):
    return quad(
        lambda x: 3 * x * x / sqrt(1 - z * x * x), 0, 1, epsabs=1e-13, epsrel=1e-13
    )[0]


def curvature(d):
    k2 = 1 - d
    z = brentq(lambda z: volume_integral(z) - k2 ** (-1.5), 0, 0.95, xtol=1e-15)
    return z / k2


def predictions(a, beta):
    def change(t):
        return beta * a * t / (1 + a * t)

    k1 = curvature(change(0.01))
    k2 = curvature(change(1))

    # If curvature really rose 100-fold, what area would the survey need?
    def implied(k):
        return volume_integral(100 * k1 * k * k) * k**3 - 1

    k = brentq(implied, 0, 1)
    return dict(
        beta=beta,
        weak=round(k1, 10),
        full=round(k2, 10),
        ratio=round(k2 / (100 * k1), 9),
        assigned_area_ratio=round(1 - change(1), 9),
        required_area_ratio=round(k * k, 9),
    )


def read():
    a, e = inputs()
    return dict(
        inputs={f.name: source.digest(f) for f in (live_prompt.OUT, live_source.OUT)},
        increment=round(a, 10),
        action_per_region=round(e, 10),
        endpoint_bound=str(ratio_limit()),
        strict_upper=str(F(100147, 114700)),
        controls=[predictions(a, b) for b in (1, 0.5, 0.1, 0.01)],
        curvature_measured=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
