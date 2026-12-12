"""Exact outward enclosures for a conditional two-latitude clock test."""

from fractions import Fraction as F
from math import factorial
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROW = HERE.parents[1]
STEP = 10**12


def atan_bounds(x):
    assert 0 < x < F(1, 4)
    high = sum((-1)**k * x**(2*k+1) / (2*k+1) for k in range(13))
    return high - x**27 / 27, high


def span(clicks, n):
    points = [(6*c-n, 6*s-n) for c, s in clicks[9:62]]
    turns = 0
    for (a, b), (c, d) in zip(points, points[1:]):
        assert 2*(a*d-b*c) > a*c+b*d > 0
        turns += b < 0 <= d
    assert turns == 6
    assert points[0][0] > 0 and points[-1][0] > 0
    start, end = [atan_bounds(F(y, x)) for x, y in (points[0], points[-1])]
    # Machin's identity and alternating series, no floating point.
    f, g = atan_bounds(F(1, 5)), atan_bounds(F(1, 239))
    lo = 12*(16*f[0]-4*g[1]) + end[0]-start[1]
    hi = 12*(16*f[1]-4*g[0]) + end[1]-start[0]
    return (lo*STEP).__floor__(), (hi*STEP).__ceil__()


def predict(cap_a, cap_b):
    assert 0 <= cap_a < cap_b < F(1, 2)
    return (1-2*cap_b)/(1-2*cap_a)


def analyse():
    provenance = json.loads((ROW/"thermal_scale/mounted.json").read_bytes())
    frozen = (ROW/"beacon_observation/results.json").read_bytes()
    digest = hashlib.sha256(frozen).hexdigest()
    assert digest == provenance["frozen_receipt_sha256"]
    marks = json.loads(frozen)
    assert marks["receiver_key_offset"] == 1597151118
    hand = marks["passive_instrument"]
    n = hand["independent_copies_per_quadrature"]
    assert n == 2**23
    # Hoeffding and a union bound for 5 panels x 65 samples x 2 axes.
    log_bound, angle = F(11776, 1000), F(821, 100000)
    assert sum(log_bound**k/factorial(k) for k in range(36)) > 130000
    assert 48 * log_bound / n < (angle - angle**3 / 6)**2
    spans = {}
    for source, link in zip((1597151106, 1597151119), marks["direct_seams"][:2], strict=True):
        assert source == link["source_key_offset"]
        ends = [(v["emission_version"], v["receiving_version"]) for v in link["identities"]]
        assert ends[0] == (9, 10) and ends[-1] == (61, 62)
        panel, = [p for p in hand["clock_panels"] if p["key_offset"] == source]
        assert panel["pulses_per_commit"] == 1
        spans[str(source)] = list(span(panel["clicks"], n))
    a, b = spans.values()
    pad = 1643 * 10**7
    assert pad > 2 * angle * STEP
    lo = F(b[0]-pad, a[1]+pad)
    hi = F(b[1]+pad, a[0]-pad)
    assert lo < 1 < hi
    w = 10 * 4**202
    quarter = predict(0, F(1, 4))
    edge = predict(F(1, 2)-F(2, w), F(1, 2)-F(1, w))
    local = predict(0, F(1, w))
    assert edge == quarter == F(1, 2) < lo < local < 1
    # First three positive terms of -log(1-1/4) give a strict lower bound.
    t = sum(F(1, 4)**k / k for k in range(1, 4))
    curvature = [1-(hi-1)/t, 1+(1-lo)/(lo*t)]
    assert F(".99664") < curvature[0] < 1 < curvature[1] < F("1.00275")
    return {
        "quarter_Lambda_R_squared_outer_if_calibrated": [str(x) for x in curvature],
        "release": provenance["release"],
        "manifest_sha256": provenance["manifest_sha256"],
        "frozen_beacon_sha256": digest,
        "emission_versions": [9, 61],
        "reception_versions_at_observer_0": [10, 62],
        "source_spans_picoradians_before_count_error": spans,
        "count_allowance_per_span_picoradians": pad,
        "B_over_A_outer_interval": [str(lo), str(hi)],
        "max_cap_fraction_if_A_is_pole": str((1-lo)/2),
        "quarter_and_edge_predictions_if_calibrated": str(edge),
        "unit_cap_at_pole_admitted": lo < local < hi,
        "physical_latitudes_established": False,
    }


if __name__ == "__main__":
    record = analyse()
    assert record == json.loads((HERE/"record.json").read_text())
    print("Verified the two spans, the ratio enclosure and three proposed geometries.")
