"""A stationary charge change and the supported optical turn inside the same aperture."""

from collections import Counter
from fractions import Fraction as Q
import json
from math import acos, pi, sqrt
from pathlib import Path

import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam.electric import (
    ElectricField,
    CHARGE_THIRDS,
    swap_term,
)
from ..bearings import read as sky

HERE = Path(__file__).resolve().parent
turn = sky.turn
ball = turn.ball
area = sky.area
# A complete six-contact cut with the original opening and its reserves inside.
BASE = 1597150000
BODY = {
    BASE + i
    for i in (
        784,
        785,
        787,
        790,
        796,
        797,
        799,
        1104,
        1105,
        1106,
        1107,
        1113,
        1114,
        1115,
        1117,
        1118,
        1119,
    )
}


def check(field, labels):
    assert field.divergence() == {u: CHARGE_THIRDS[a] for u, a in labels.items()}


def circuit(field, sites, x, n, v):
    _, a, b, j = sites
    # All four matrix columns on both used seams, including the swapped term.
    for i, k in ((a, b), (b, j)):
        assert np.array_equal(ball.swap(field.read(i, k)), ball.swap(0))
    g = turn.pulse.step.rec.START
    g = g @ (sqrt(2) * g.conj().T)
    turn.near(g, turn.HOME)
    h = 2 * acos(((1 - x) / (1 + x)) ** 0.25)
    axes = np.linalg.eigh(sky.matrix(n))[1][:, ::-1]
    radial = turn.follow(g, axes, h)
    turn.near(
        ball.marginal(radial) / turn.weight(radial), (turn.UNIT + x * sky.matrix(n)) / 2
    )
    other = turn.leg(radial, (turn.UNIT + x * sky.matrix(v)) / 2)
    end = turn.leg(other, turn.UNIT / 2)
    table = turn.joint(end)
    t = sky.tangent(table)
    b2 = (1 - sqrt(1 - x * x)) / (1 + sqrt(1 - x * x))
    turn.near(t, -b2 * np.cross(n, v) / (1 - b2 * (n @ v)))
    # The independent generator uses the measured comparison on one arc.
    c = float(n @ v)
    s = np.linalg.norm(np.cross(n, v))
    minus_t = -float(t @ np.cross(n, v)) / s
    b2_obs = minus_t / (s + minus_t * c)
    return dict(
        kept=round(turn.weight(end), 12),
        table=sky.clean(table),
        signed_half_tangent=round(-minus_t, 12),
        slope_square=round(((1 + b2_obs) / (1 - b2_obs)) ** 2, 12),
    )


def read():
    pin = area.HERE / "record.json"
    labels = json.loads(pin.read_bytes())
    parent = ball.path(None)
    for k in ("release", "manifests", "sites"):
        assert labels[k] == parent[k]
    assert labels["port_sha256"] == area.digest(area.ports.HERE / "record.json")
    assert labels["faces"][0] == [0, 1, 5]
    n, v = [area.ports.trial(i)[0] for i in (0, 1)]
    turn.near(n @ v, 1 / sqrt(5))
    source, cols, _, _, _, rows, g, _, covered = ball.pilot.geometry(None)
    assert source["ports_sha256"] == parent["ports"] and BODY <= set(covered)
    core = parent["sites"] + parent["reserve"]
    assert set(core) < BODY
    cut = sorted(nx.edge_boundary(g, BODY))
    assert len(cut) == 6 and len({u for c in cut for u in c}) == 12
    for u in BODY:
        assert {v for v, _, s in rows[u] if s != 3} == set(g[u])
    for u, w in cut:
        assert u not in core and any(k == u and s != 3 for k, _, s in rows[w])
    stocks = dict.fromkeys(g, 4)
    stocks.update(zip(core, [1, 1, 2, 1, 1, 1, 5, 5], strict=True))
    initial = Counter({(u, w): f for u, w, f in parent["fields"]})
    outside = g.subgraph(set(g) - BODY)
    # Two extra lower singles balance the six outside colours.
    # Feed their opening divergence using only exterior paths.
    paths = []
    for i, drain in enumerate((BASE + 786, BASE + 1163)):
        stocks[drain] = 5
        dist = nx.single_source_shortest_path_length(outside, drain)
        for _, w in cut[3 * i : 3 * i + 3]:
            stocks[w] = 1
            path = [w]
            while w != drain:
                next_w = min(t for t in outside[w] if dist[t] < dist[w])
                initial[min(w, next_w), max(w, next_w)] += 1 if next_w > w else -1
                w = next_w
                path.append(w)
            paths.append(path)
    field = ElectricField(g.edges, initial)
    check(field, stocks)
    assert field.enclosed(BODY) == 0 and all(field.read(*e) == 0 for e in cut)
    empty = stocks.copy()

    def flip(u, w):
        op = swap_term(stocks[u], stocks[w], field.read(u, w))
        field.apply_term(u, w, op)
        stocks[u], stocks[w] = op.left, op.right
        check(field, stocks)

    def curl():
        return [
            [i, int(c)]
            for i, col in enumerate(cols)
            if (
                c := sum(
                    sign * (field.read(*e) - initial[e]) for e, sign in col.items()
                )
            )
        ]

    def turns():
        mid = (n + v) / np.linalg.norm(n + v)
        return [circuit(field, core[:4], sqrt(2 / 3), n, k) for k in (v, mid)]

    x = sqrt(2 / 3)
    h = 2 * acos(((1 - x) / (1 + x)) ** 0.25)
    five = [turn.triangle(i, h) for i in turn.VALS]
    assert abs(five[2]["x"] - x) < 1e-12
    opening = turns()
    for e in cut[:-1]:
        flip(*e)
    control = curl()
    assert control and field.enclosed(BODY) == 5
    flip(*cut[-1])
    assert field.enclosed(BODY) == 6 and curl() == []
    for u, w in g.edges:
        assert field.read(u, w) - opening_flux(initial, u, w) == int(u in BODY) - int(
            w in BODY
        )
    charged = turns()
    assert opening == charged
    alternate = circuit(field, core[:4], 3 / 5, n, v)
    assert alternate["slope_square"] == 1.5625
    for e in reversed(cut):
        flip(*e)
    assert stocks == empty and all(
        field.read(u, w) == opening_flux(initial, u, w) for u, w in g.edges
    )
    return {k: parent[k] for k in ("release", "manifests", "ports", "sites")} | dict(
        area_sha256=area.digest(pin),
        blank_five_turns=[t["half_angle_tangent"] for t in five],
        body=sorted(BODY),
        contacts=[list(e) for e in cut],
        exterior_paths=paths,
        outward_thirds=[0, 6, 0],
        missing_last_circulations=control,
        added_quadratic=str(Q(6, 36)),
        port_edge=[0, 1],
        empty=opening,
        charged=charged,
        changed_station=alternate,
        minimum_slope_square_excess_per_alpha_at_nominal_S=f"{18 * pi / (5 * 4**202 * 1.6309682414):.9e}",
    )


def opening_flux(initial, u, w):
    return initial[u, w] - initial[w, u]


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
