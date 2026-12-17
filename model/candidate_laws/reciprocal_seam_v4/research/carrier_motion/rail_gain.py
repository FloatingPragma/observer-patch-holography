"""Test whether the AB exchange and pulse jointly price one conserved generator."""

import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb

from ...openwave.row_26 import q_shape as shape
from .rail_caps import HERE, decode, digest, qa, qr, read
from .rail_power import bound

ERROR = F(1, 100000)
PI = (F(333, 106), F(355, 113))


def box(answer, eps=ERROR):
    p = F(str(answer["hop"]))
    o = F(str(answer["odd"]))
    assert p > eps and answer["change"] == 4
    values = [
        pi * (F(1, 2) - o - t) / (4 * (p + s))
        for pi, s, t in product(PI, [-eps, eps], [-eps, eps])
    ]
    return min(values), max(values)


def noise(m):
    return (
        sum(F(2 * comb(2 * m, m - j), j * comb(2 * m, m)) for j in range(1, m + 1))
        * ERROR
        / qa.PHASE
    )


def make():
    cap = read("rail_caps")
    p, h, s, idx = qr.apparatus()
    g = p.chart
    link = s.edges[1]
    assert link == tuple(cap["ordered_edges"][1])
    data = json.loads(shape.OUT.read_bytes())
    assert (
        cap["source"]["manifest_sha256"]
        == data["manifest"]
        == p.faces["runs"]["level202-r3000"]
    )
    e, w, _ = shape.observed(g, h, s, idx)
    assert e == {link: F(1), link[::-1]: F(-1)}
    gain = shape.linear((18, e), (-18, w))
    assert gain[link] == 3
    # Independent inverse step on the opening u=(e,0). The previous electric
    # entry equals e. One forward step from this pair returns (e,0).
    r = [
        sum((e.get(d, F()) for d in bd), F()) / (9 * area)
        for bd, area in zip(g.boundary, g.area, strict=True)
    ]
    same, z = qr.fb.step(g, (defaultdict(F, e), r))
    assert shape.linear((1, same), (-1, e)) == {} and not any(z)
    w1, z1 = qr.fb.step(g, (defaultdict(F, e), [F()] * len(r)))
    assert shape.linear((1, w1), (-1, w)) == {} and all(
        a + b == 0 for a, b in zip(r, z1, strict=True)
    )
    values = {}
    for name in ("base", "gain", "shape", "outside"):
        row = data["settings"][name]
        turns = {g.index[tuple(d)]: v for i, d, v in row["turns"]}
        launch = shape.turns(g, turns)
        if name == "gain":
            assert launch == gain
        answer = shape.visit(h, s, idx[0], launch)
        assert abs(answer["detuning"] - row["records"]["AD"]["detuning"]) < 1e-13
        values[name] = box(row["records"]["AD"])
    delta = (
        values["gain"][0] - values["base"][1],
        values["gain"][1] - values["base"][0],
    )
    assert delta[0] < F(1, 9) < delta[1]
    assert all(values[k][0] <= 0 <= values[k][1] for k in ("base", "shape", "outside"))
    # The signed phase displacement at zero is exactly 54*(previous-current).
    start = qr.sharp(h, s, idx[0], False)
    signed = [qa.phase_probe(g, start, link, link, 18, qa.PHASE * t) for t in (-1, 1)]
    lags = [decode(z) for z in cap["responses"]]
    assert (
        lags[1][1, 1]
        == (signed[0] - signed[1]) / (2 * qa.PHASE)
        == 54 * sum(9 * a * x * x for a, x in zip(g.area, r, strict=True))
        == 9
    )
    assert (
        2
        * F(1, 108)
        * 54**2
        * sum(9 * a * x * x for a, x in zip(g.area, r, strict=True))
        == 9
    )
    result = {}
    for m in (1, 2, 7):
        lower = F(bound(lags[: m + 1])[1, 1])
        cut = (lower - noise(m)) / 81
        result[str(m)] = {
            "B": str(lower),
            "generator_floor_at_resolution": str(cut),
            "minimum_gap_at_resolution": str(cut - delta[1]),
        }
    assert F(result["1"]["minimum_gap_at_resolution"]) < 0
    assert F(result["2"]["minimum_gap_at_resolution"]) > F(12, 1000)
    assert F(result["7"]["minimum_gap_at_resolution"]) > F(153, 10000)
    return {
        "scope": "2a. AD gain at fixed action and pulse calibration. Conditional incompatibility of full mixed work, aligned linear displacements and a common positive stationary continuous generator. The centred discrete balance passes.",
        "source": cap["source"],
        "inputs": {
            f.name: digest(f)
            for f in (HERE / "rail_caps.json", HERE / "rail_power.json", shape.OUT)
        },
        "probability_and_pulse_mean_tolerance": str(ERROR),
        "contact": link,
        "added_AB": str(gain[link]),
        "detuning_bounds": {k: list(map(str, v)) for k, v in values.items()},
        "gain_minus_base_bounds": list(map(str, delta)),
        "pulse_bounds": result,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
