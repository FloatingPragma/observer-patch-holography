"""Synthetic adjacent-mode spacing comparisons at two independently clocked rims."""

from hashlib import sha256
import json
from math import exp, pi
from pathlib import Path

from scipy.integrate import quad
from . import nested_rays as nested

OUT = Path(__file__).with_suffix(".json")
INNER, OUTER = nested.LEFT, nested.RIGHT
MOVE = (0.17, -0.09)
DRIFT = (-0.21, 0.13)


def integrated(reader, lo=INNER, hi=OUTER):
    """Use the spherical shape and mean lapse readings alone."""

    def f(x):
        b, n = reader(x)
        return b / 3 - n

    mean = quad(f, lo, hi, epsabs=1e-13, epsrel=1e-13)[0] / (hi - lo)
    return (hi * f(hi) - lo * f(lo)) / (hi - lo) + 2 * mean


def profile(x, case):
    # Finite families with the required first variations on the annulus.
    g = 0 if case in ("clock", "flat") else 4 / x
    phi = 0 if case in ("space", "flat") else -4 / x
    if case == "hidden" and x < 2:
        # dC_hidden/dx = 48[(x-1)(2-x)]² (3-2x) on this section.
        phi += quad(lambda r: 48 * ((r - 1) * (2 - r)) ** 2 * (3 - 2 * r) / r**3, 2, x)[
            0
        ]
    return g, phi


def observable(pairs):
    """Each [radial, ring] pair uses one local frequency convention."""
    a, b = [radial / ring for radial, ring in pairs]
    return 1 - (b - a) / pi


def spacings(t, case, motion=(0, 0), drift=(0, 0)):
    a, b = [x * exp(t * h) for x, h in zip((INNER, OUTER), motion, strict=True)]
    assert 1 < a < b < 3

    def path(x):
        g, phi = profile(x, case)
        return exp(t * (g - phi))

    distance = quad(path, a, b, epsabs=1e-13, epsrel=1e-13, points=[2])[0]
    pairs = []
    for x, c in zip((a, b), drift, strict=True):
        rate = exp(t * c)
        lapse = exp(t * profile(x, case)[1])
        pairs.append([1 / (2 * rate * lapse * distance), 1 / (2 * pi * rate * x)])
    return pairs


def read():
    data = json.loads(nested.OUT.read_bytes())
    assert data["radii"] == [INNER, OUTER]
    rows = {}
    for case in data["synthetic"]:

        def reader(x, case=case):
            return nested.contrast(x, case)

        radial = nested.held(reader, b=0)
        rows[case] = dict(
            from_nested=integrated(reader),
            from_radial=(radial["half_echo"] + OUTER * radial["log_spacing"])
            / (OUTER - INNER),
        )
    t = 0.01
    cases = {}
    for name, geometry, move, drift in [
        ("flat", "flat", MOVE, DRIFT),
        ("fixed", "equal", (0, 0), (0, 0)),
        ("changed_clocks", "equal", (0, 0), DRIFT),
        ("moved", "equal", MOVE, DRIFT),
    ]:
        pairs = spacings(t, geometry, move, drift)
        cases[name] = dict(spacings=pairs, W=observable(pairs))
    return dict(
        chart=data["chart"],
        nested_sha256=sha256(nested.OUT.read_bytes()).hexdigest(),
        radii=data["radii"],
        stations=[291, 288],
        synthetic_slopes=rows,
        parameter=t,
        log_radius_slopes=list(MOVE),
        log_clock_slopes=list(DRIFT),
        synthetic_pairs=cases,
        measured_optical_spacing=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
