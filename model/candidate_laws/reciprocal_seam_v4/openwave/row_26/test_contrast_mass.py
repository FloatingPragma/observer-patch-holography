"""Independent checks of the entropy contrast and matched spherical control."""

from fractions import Fraction as Q
import json
from math import log

import numpy as np
from scipy.integrate import quad

from . import contrast_mass as c


def test_input_and_bound():
    rec = json.loads(c.OUT.read_bytes())
    assert rec == c.read()
    data = json.loads(c.INPUT.read_bytes())
    ranks = json.loads(c.INPUT.with_name("branch_bounds.json").read_bytes())["ranks"]
    assert tuple(ranks) == c.DIMS

    def entropy(raw):
        return -sum(
            (w / 1e10) * log(w / 1e10 / d) for w, d in zip(raw, ranks, strict=True)
        )

    lo, hi = map(Q, rec["gain_interval_nats"])
    assert (
        float(lo)
        < entropy(data["through_lag"][2]["rival"]) - entropy(data["reference"])
        < float(hi)
    )
    assert Q(rec["R_peak_mass_difference_lower"]) > Q(80628, 10**8)
    assert rec["measured_mass_difference"] is None


def test_control():
    control = c.same_total()
    a, b, h, k = (Q(control[key]) for key in ("a", "b", "c", "R_A"))

    def v(t, u):
        # Simpson extrapolation, exact through degree six.
        def sim(n):
            vals = []
            for j in range(n + 1):
                z = Q(j, n) ** 2
                vals.append(z * (1 + t * z + u * z * (1 - z)))
            return (
                vals[0] + vals[-1] + 4 * sum(vals[1::2]) + 2 * sum(vals[2:-1:2])
            ) / (3 * n)

        return (64 * (16 * sim(8) - sim(4)) - (16 * sim(4) - sim(2))) / (63 * 15)

    assert k**3 * v(a, 0) == v(b, h)
    assert Q(control["M_A"]) == Q(control["M_B"])
    assert 3 * b > 2 * h > 0 and Q(333, 106) * (k * k - 1) > Q(3213, 10**6)


def test_common_cosmological_term_and_exterior_penalty():
    # Different sources at the same areal coordinate, G=1 and Lambda=.003.
    def a(r):
        return 0.006 * r**3

    def b(r):
        return 0.005 * r**3 * (2 - r * r)

    def y(m, r):
        return np.sqrt(1 - 2 * m(r) / r - 0.001 * r * r)

    def density_difference(r):
        return 2 * r * (b(r) - a(r)) / (y(a, r) * y(b, r) * (y(a, r) + y(b, r)))

    direct = quad(lambda r: r * r * (1 / y(b, r) - 1 / y(a, r)), 0, 1)[0]
    assert abs(direct - quad(density_difference, 0, 1)[0]) < 1e-15
    peak = np.sqrt(0.012 / 0.025)
    tail = quad(lambda r: 0.025 * r**4 - 0.012 * r**2, peak, 1)[0]
    shell = a(1.001) - a(1)
    assert abs(b(1) - a(1.001) - (b(peak) - a(peak) - tail - shell)) < 1e-15
