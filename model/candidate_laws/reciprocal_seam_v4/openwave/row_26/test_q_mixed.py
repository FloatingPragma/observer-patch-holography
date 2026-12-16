"""Check the impossibility margins and the three-stop moment reconstruction."""

import json
from collections import defaultdict
from fractions import Fraction as F

from . import q_mixed as m


def test_residual_bounds():
    raw = json.loads(m.OUT.read_bytes())
    assert raw == json.loads(json.dumps(m.report(), default=str))
    p, n = (raw["certificates"][key] for key in ("positive", "zero"))
    lo, hi = map(F, p["log_over_chi"])
    a, b = map(F, n["log_over_chi"])
    assert F("-.020169") < lo < hi < F("-.014351")
    assert F("-.006763") < a < b < F("-.004158")
    assert lo - 5 * b > F(".000621")
    assert (p["target_over_log2"], n["target_over_log2"]) == (3, 0)
    assert p["abs_sum"] == 23
    assert sum(abs(x - 5 * y) for x, y in zip(m.POSITIVE, m.ZERO, strict=True)) == 59


def test_direct_curl_moments():
    """Apply D three times directly, without a free write or a Gram inversion."""
    p, h, s, order = m.gen.q.apparatus()
    g = p.chart
    prices = json.loads(m.OUT.read_bytes())["log_prices_over_chi"]
    for name in m.SETTINGS:
        for u, bounds in zip(
            m.w.fields(g, h, s, order, name), prices[name], strict=True
        ):
            moments = [sum(x * x for x in u.values()) / 2]
            for _ in range(3):
                v = defaultdict(F)
                for area, bd in zip(g.area, g.boundary, strict=True):
                    curl = sum(u[d] for d in bd) / (9 * area)
                    for d in bd:
                        v[d] += curl
                        v[d[::-1]] -= curl
                moments.extend(
                    (
                        sum(u[d] * x for d, x in v.items()) / 2,
                        sum(x * x for x in v.values()) / 2,
                    )
                )
                u = v
            denoms = (1, 6, 30, 140, 630, 2772, 12012)
            lo = sum(x / d for x, d in zip(moments, denoms, strict=True))
            assert (lo, lo + moments[-1] / 24024) == tuple(map(F, bounds))
