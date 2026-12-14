"""Exact first incident currents on the six neighbours of face 127."""

from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
import json
from math import atan2, degrees, sqrt
from pathlib import Path

from . import triangle_echo as echo

OUT = Path(__file__).with_suffix(".json")
CENTRE = 127
RING = [39, 41, 128, 126, 138, 113]
PROBES = [39, 41, 113]
OWNERS = {7: 87, 40: 84, 45: 105, 47: 104, 115: 325}
H = F(1, 3)


def graph(chart, w):
    sides = defaultdict(list)
    for i, border in enumerate(chart.curl):
        for k in border:
            sides[k].append(i)
    links = [defaultdict(F) for _ in chart.curl]
    for k, (a, b) in sides.items():
        assert chart.curl[a][k] * chart.curl[b][k] == -1
        links[a][b] += w if k == 123 else 1
        links[b][a] = links[a][b]
    return links


def angle(v):
    # Components in the regular hexagon with 39 at zero and 41 at +60 degrees.
    a, b, c, d, e, f = map(float, v)
    return round(
        degrees(atan2(sqrt(3) * (b + c - e - f), 2 * (a - d) + b - c - e + f)), 7
    )


def observation(chart, relay, gain, w):
    links = graph(chart, w)
    # The first mirror increment, followed by the first step onto the ring.
    drive = echo.impulse(chart, w, [0, 1, 0], relay)
    assert drive[0] == 0 and drive[1] > 0
    z = gain * drive[1]
    x = [H**2 * z * links[relay].get(i, 0) for i in RING]
    flow = [v * v / 4 for v in x]
    first = [
        z * echo.impulse(chart, w, [int(i == j) for i in echo.PORTS], relay)[1]
        for j in echo.PORTS
    ]
    assert first[1] == H * sum(x)
    west, mid, east = first
    return dict(
        mirror=relay,
        owner=OWNERS[relay],
        gain=str(gain),
        w=str(w),
        spokes=[str(v) for v in x],
        incoming=[str(y) for y in flow],
        earlier=[i for i, v in zip(RING, x, strict=True) if v],
        first_346=[str(y) for y in first],
        electric_degrees=angle([mid, 0, east, 0, west, 0]),
        current_degrees=angle(flow),
    )


def read():
    chart, _, _, src = echo.sphere_input.build(False)
    raw = echo.OUT.read_bytes()
    rec = json.loads(raw)
    assert rec["source"] == src
    w = graph(chart, F(1))
    assert all(sum(s.values()) <= 6 * a for s, a in zip(w, chart.areas, strict=True))
    assert set(w[CENTRE]) == set(RING)
    for i, j in enumerate(RING):
        assert w[CENTRE][j] == chart.areas[j] == 1
        assert {k: v for k, v in w[j].items() if k in RING} == {
            RING[(i + d) % 6]: 1 for d in [-1, 1]
        }
    candidates = set().union(*(w[i] for i in RING)) - set(echo.PORTS)
    for i in echo.PORTS:
        candidates -= set(w[i])
    assert candidates == set(OWNERS)
    for i, owner in OWNERS.items():
        assert any(owner in chart.seams[k] for k in chart.curl[i])
    for owner, ids in [(344, [39, 41, 127]), (368, [113, 39, 127])]:
        assert all(any(owner in chart.seams[k] for k in chart.curl[i]) for i in ids)
    pairs = []
    for j in RING:
        (k,) = set(chart.curl[j]) & set(chart.curl[CENTRE])
        pairs.append([k, *chart.seams[k], chart.curl[j][k]])
    rows = [
        observation(chart, i, F(1, 4) if i == 45 else F(1), F(1))
        for i in sorted(candidates)
    ]
    rows.append(observation(chart, 40, F(1), F(1, 2)))
    for row in rows:
        if row["mirror"] == 40:
            assert row["first_346"] == rec["by_weight"][row["w"]]["echo"]["single"][0]
    return dict(
        source=src,
        triangle_echo_sha256=sha256(raw).hexdigest(),
        ring=RING,
        seam_owner_owner_outward_sign=pairs,
        rows=rows,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
