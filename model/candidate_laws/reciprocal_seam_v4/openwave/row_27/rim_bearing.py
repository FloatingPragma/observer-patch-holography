"""Do two equal-count reflectors agree on the sine of one crossing?"""

from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
import json
from math import asin, atan2, cos, degrees, pi, sin
from pathlib import Path

from . import front_ruler as fr

OUT = Path(__file__).with_suffix(".json")
# Consecutive oriented contacts around each aperture. The two contacts
# to 248 at 251 remain distinct and both are silent at the leading edge.
SEAMS = {251: [956, 959, 933, 932, 929, 928], 257: [958, 957, 963, 962, 960, 959]}


def propagate(chart, i, j, gain):
    """Exact unit potential pulse. Keep both flux and all electric openings."""
    e = defaultdict(F, chart.curl[i])
    p = defaultdict(F)
    taps = []
    for _ in range(4):
        for face, edges in enumerate(chart.curl):
            if val := sum(s * e.get(k, 0) for k, s in edges.items()):
                p[face] -= F(val, 3)
        for face, v in p.items():
            for k, s in chart.curl[face].items():
                e[k] += v * s / (3 * chart.areas[face])
        for k, s in chart.curl[j].items():
            e[k] += gain * s * p.get(j, 0)
        taps.append([p.get(i, 0), *[-chart.curl[i][k] * e[k] for k in SEAMS[i]]])
    return taps


def compare(chart, i, j, gain=F(1)):
    trial, blank = [propagate(chart, i, j, strength) for strength in [gain, F(0)]]
    rows = [
        [x - y for x, y in zip(a, b, strict=True)]
        for a, b in zip(trial, blank, strict=True)
    ]
    n = next(t for t, row in enumerate(rows, 1) if row[0])
    assert all(not any(r) for r in rows[: n - 2])
    assert rows[n - 2][0] == 0 and any(rows[n - 2][1:])
    return dict(
        sender=i,
        mirror=j,
        gain=str(gain),
        count=n,
        first_spokes=[str(x) for x in rows[n - 2][1:]],
        first_flux=str(rows[n - 1][0]),
    )


def angle(row, power):
    weights = [float(F(x)) ** power for x in row["first_spokes"]]
    return atan2(
        sum(w * sin(k * pi / 3) for k, w in enumerate(weights)),
        sum(w * cos(k * pi / 3) for k, w in enumerate(weights)),
    )


def run():
    chart, _, _, src = fr.sphere_input.build(False)
    raw = fr.OUT.read_bytes()
    ref = json.loads(raw)
    assert src == ref["source"]
    counts = {(i, j): (n, p) for i, j, n, p in ref["held"]}
    apertures = {}
    for i, ids in SEAMS.items():
        assert set(ids) == set(chart.curl[i])
        rows = []
        for k, other in zip(ids, ids[1:] + ids[:1], strict=True):
            assert len(set(chart.seams[k]) & set(chart.seams[other])) == 1
            (face,) = [j for j, _ in chart.sides[k] if j != i]
            rows.append([k, *chart.seams[k], face, -chart.curl[i][k]])
        apertures[str(i)] = rows
    reports = []
    bearings = []
    for i, j in ((251, 257), (257, 251)):
        radial = compare(chart, i, 237)
        crossing = compare(chart, i, j)
        reports.extend([radial, crossing])
        responses = [
            abs(angle(radial, power) - angle(crossing, power)) for power in (1, 2)
        ]
        assert abs(responses[0] - responses[1]) < 1e-12
        bearings.append(responses[0])
    reports.append(compare(chart, 251, 255))
    for r in reports:
        j = r["mirror"]
        if j == 237:
            (row,) = [a for a in ref["hub"] if a[0] == r["sender"]]
            n, p = row[-2:]
        else:
            n, p = counts[r["sender"], j]
        assert n == r["count"] and abs(float(F(r["first_flux"])) - p) < 1e-12
    control = compare(chart, 251, 257, F(1, 81))
    assert control["first_flux"] == reports[-1]["first_flux"]
    assert control["first_spokes"] == reports[-1]["first_spokes"]
    return dict(
        source=src,
        front_ruler_sha256=sha256(raw).hexdigest(),
        contacts=apertures,
        unit=reports,
        attenuated=control,
        incidence_degrees=[round(degrees(x), 7) for x in bearings],
        conditional_optical_ratio_257_to_251=round(
            sin(bearings[0]) / sin(bearings[1]), 12
        ),
        direction_error_bound_radians=round(asin(6 * 2e-7 * 243), 10),
        proper_radius=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
