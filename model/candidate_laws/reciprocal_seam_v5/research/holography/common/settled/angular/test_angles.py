"""Independent checks of the directions, the cap calculation and order witnesses."""

import json
from math import acos, cos, pi, sin, sqrt

import networkx as nx
import pytest
from scipy.integrate import quad

from . import angles as a


def test_receipts():
    result = a.run()
    assert (a.HERE / "result.json").read_text() == json.dumps(result, indent=2) + "\n"
    t = result["extended_receivers"]["witnesses"]
    assert 29.99 < t[0]["C"]["diameter_deg"] < 30
    assert 18 < t[1]["C"]["diameter_deg"] < 19
    assert t[1]["arrival_796_at_1113"] < 1.6 < t[0]["arrival_796_at_1113"]
    assert len(result["world_display"]) == 8


def test_distance_control():
    arrivals, rows, _ = a.records()
    d = a.windows(arrivals, rows)
    g = nx.Graph()
    for k, r in rows.items():
        for j, m in zip(r["peer"], r["rank"], strict=True):
            if m:
                g.add_edge(int(k), j)
    for s in (a.P, a.Q):
        for h in a.HOMES:
            if h in g:
                assert nx.shortest_path_length(g, s, h) == d[h, s]
    d[a.P, a.Q] = d[a.Q, a.P] = 2
    with pytest.raises(AssertionError):
        a.reciprocal(d)


def test_spherical_slices():
    # Integrate the overlap by solid-angle slices about the second direction.
    records = json.loads((a.HERE / "result.json").read_text())
    for group in ["original_seven", "extended_receivers"]:
        for rec in records[group]["witnesses"]:
            theta = rec["A"]["diameter_deg"] * pi / 180
            for k, item in rec.items():
                if not k.startswith("count"):
                    continue
                x, y = (j * pi / 180 for j in item["cap_half_angles_deg"])

                def arc(t, x=x, theta=theta):
                    q = (cos(x) - cos(theta) * t) / (sin(theta) * sqrt(1 - t * t))
                    return 2 * acos(max(-1, min(1, q)))

                value, _ = quad(arc, cos(y), 1, points=[cos(theta - x)], epsabs=1e-10)
                assert abs(value - item["common_solid_angle_sr"]) < 1e-7
