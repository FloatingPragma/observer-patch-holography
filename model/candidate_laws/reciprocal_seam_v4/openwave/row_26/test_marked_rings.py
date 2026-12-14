"""The fixed-volume direction checked with three independent rest records."""

from fractions import Fraction as F
import json
from math import log

import numpy as np

from . import contact_tensor as t
from . import marked_volume as m


def moments(o, i):
    """Radius times the spatial ticket sum, from outer and inner odd changes."""
    scores = [2 * o, 2 * o + i, o + 2 * i, 2 * o + i, 2 * o]
    return tuple(
        j * sum(int(a) * v for a, v in zip(w, scores, strict=True))
        for j, w in enumerate(t.reg.TICKETS, 1)
    )


def test_exact_fixed_direction():
    # 16 times the all-equal change plus 36 times the coherent one.
    o = -F(16, 3)
    i = o + F(36, 3)
    da, dc = 3 * (o + i) / 4, 3 * o / 8
    assert da == 1 and dc == -2 and 2 * da + dc == 0
    d = moments(o, i)
    assert d == (48, 48, -592)
    # Required eta times 4 pi L^2 in units ln(2) / 4800.
    assert [x / j**3 for j, x in enumerate(d, 1)] == [48, 6, -F(592, 27)]
    # Coefficients of the general response for nonzero retention.
    assert moments(0, F(4, 3)) == (16, 112, 272)
    assert moments(-F(4, 3), F(4, 3)) == (8, -16, -216)
    assert 272 - 216 * 4 == -592 and 16 - 8 * 8 == -48
    # Zero retention, mix one all-equal and two coherent copies at random.
    assert moments(-F(1, 9), F(1, 9))[0] == F(2, 3)
    assert 4 * (16 + 36 + 52) * F(1, 10000) * (366 + 204) < 24


def test_regional_entropy_from_the_colour_tables():
    trials = json.loads(m.OUT.read_bytes())["trials"]
    endpoint = F(101, 100)
    u, p, r = m.fractions(endpoint)
    assert u + p + r == 1 and min(u, p, r) > 0
    assert trials["fixed"]["volume"] == m.UNIT
    assert abs(trials["fixed"]["area"] / m.UNIT - float(endpoint**-2)) < 1e-10
    arms, layers = m.g.prepare()
    settings = t.c.effects(), t.pulses(), t.survey.meter()
    ref = arms["reference"]
    base, other = t.reports(ref, layers, settings)
    # The launch changes, while both instruments and every ticket stay fixed.
    # Derivatives from tables, including complements, not via the energy formula.
    local = np.zeros(8)
    remote = np.zeros(8)
    for label, weight in (("same", 16), ("coherent", 36)):
        bulk, received = t.reports(arms[label], layers, settings)
        local += weight * t.combine(bulk, base)
        remote += weight * t.combine(received, other)
    for slot, sign in [(local, 1), (remote, -1)]:
        entropy = t.sb.tickets(0) @ slot / t.SCALE
        observed = np.arange(1, 4) * entropy * 2400 / log(2)
        np.testing.assert_allclose(
            observed, sign * np.array([48, 48, -592]), rtol=0, atol=1e-9
        )


def test_any_shared_fixed_volume_tangent():
    columns = [moments(1, 0), moments(0, 1)]
    first, second = [(b - 8 * a, c - 27 * a) for a, b, c in columns]
    assert first == (48, 204) and second == (-12, -120)
    assert first[0] * second[1] - second[0] * first[1] == -3312
