"""Independent two-letter block evolution. Read only three arrival flags."""

import json
from math import cos, hypot, pi, sin
import numpy as np

from . import branch_clock as b


def test_registration_gauss_and_receipt():
    db = json.loads(b.OUT.read_text())
    calc = json.loads(json.dumps(b.report()))
    for got, held in zip(calc["tours"], db["tours"], strict=True):
        for key in ("chance", "resolved"):
            assert abs(got.pop(key) - held.pop(key)) < 1e-14
    assert abs(calc.pop("minimum_hop") - db.pop("minimum_hop")) < 1e-14
    assert calc == db
    assert db["priority_and_leaf"] == [[16, 2684], [19, 2679], [20, 2645]]
    s = b.sector((2684, 2679, 2645), 2684)
    assert len(s.words) == 12
    for w, f in zip(s.words, s.fluxes, strict=True):
        q = {i: (-3 if t == 5 else 1) for i, t in zip(s.owners, w, strict=True)}
        assert sum(f) == q[b.HUB]
        assert all(t == -q[v] for t, (_, v) in zip(f, s.edges, strict=True))
    bad = b.Sector(s.edges, dict(zip(s.owners, s.initial, strict=True)), [-2] * 3)
    assert bad.exterior[bad.owners.index(b.HUB)] == 3
    assert db["increases"] == [8] * 3 and db["price_numerator"] == [3, 11]


def test_three_flags_sufficient_and_nothing_earlier():
    # Index the hub by 0. A word is (position of colour 3, position of 5).
    def turn(v, j):
        out = {}
        g = pi / 4

        def exchange(k):
            return j if k == 0 else 0 if k == j else k

        for (x, y), amp in v.items():
            swapped = (exchange(x), exchange(y))
            price = 3 if not y else 11
            other = 3 if not swapped[1] else 11
            d = (other - price) / 216
            w = hypot(g, d)
            h = amp * np.exp(-1j * (price / 108 + d + g))
            out[x, y] = out.get((x, y), 0) + h * (cos(w) + 1j * d * sin(w) / w)
            out[swapped] = out.get(swapped, 0) + h * 1j * g * sin(w) / w
        return out

    for r in json.loads(b.OUT.read_text())["tours"]:
        a, *visits = [1 + "ABC".index(k) for k in r["order"]]
        forward = visits[0] == a % 3 + 1
        assert r["elapsed"] == (9 if forward else 12)
        v = {(a, 0): 1.0}
        positions = []
        for t in range(1, 16):
            v = turn(v, 1 + (t - 1) % 3)
            next_flag = {w: z for w, z in v.items() if w[0] == visits[0]}
            if next_flag:
                assert sum(abs(z) ** 2 for z in next_flag.values()) > 0
                v = next_flag
                positions.append(t)
                visits.pop(0)
                if not visits:
                    break
        assert positions == r["moves"][1::2]
        assert abs(sum(abs(z) ** 2 for z in v.values()) - r["chance"]) < 1e-14
        assert r["chance"] > 0.00194 and abs(r["resolved"] - r["chance"]) > 2e-7
    assert (1 - 0.0152) ** 1600 + (1 - 0.0019) ** 1600 < 0.05
