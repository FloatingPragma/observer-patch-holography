"""Push the registered pulse forward and audit the two independent orders."""

import json
from copy import deepcopy
from itertools import pairwise
from math import atanh, hypot, pi, sin

import numpy as np
import pytest
from scipy.sparse import lil_matrix

from . import seam_clock as s


def read(path):
    return json.loads(path.read_bytes())


OLD = read(s.base.INPUT)
NEW = read(s.INPUT)
EARLY = read(s.prior.INPUT)
OUT = read(s.HERE / "seam_clock.json")
TOURS = OLD["tours"]
HOMES = [r["home"] for r in OLD["receivers"]]


def compare(old, new):
    return s.compare(TOURS, HOMES, old, new, EARLY["panels"][0], EARLY["laps"])


def test_replay():
    assert s.make() == OUT
    assert OUT["trial_failure"] < 2.1e-11
    assert (
        OUT["manifest_sha256"]
        == "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )


def test_independent_push():
    path = s.HERE / "outer_chart.json"
    assert s.digest(path) == OUT["registration_sha256"]
    d = read(path)["support"]
    edges = d["field"]
    areas = np.array(d["areas"])
    C = lil_matrix((len(edges), len(areas)))
    addresses = {}
    for i, (a, _, b, _, j, k) in enumerate(edges):
        C[i, j] = 1
        if k >= 0:
            C[i, k] = -1
        addresses[str(a), str(b)] = i, 1
        addresses[str(b), str(a)] = i, -1
    C = C.tocsr()
    for i, est in enumerate(OUT["estimates"]):
        homes = HOMES[:: (-1) ** i]
        index, sign = addresses[tuple(homes)]
        strength = [1 / 16, 3 / 64][i]
        v = np.zeros(len(edges))
        v[index] = sign
        F = 18 * strength * (C.T @ v)
        E = np.zeros(len(edges))
        meter = NEW["receivers"][i]
        controls = {tuple(c["edge"]): c for c in meter["calibration"]}
        u = s.rows(TOURS, homes)
        _, r = s.reverse(TOURS, u, meter, True)
        for j, o in enumerate(est["reverse_order"]):
            for rec in meter["series"][o]["taps"]:
                edge = tuple(rec["edge"])
                pilot = controls[edge]
                a, w = addresses[edge]
                g = (
                    s.prior.signed(pilot["counts"])
                    * s.rows(TOURS, edge)[pilot["pilot"]]
                )
                assert abs(s.prior.signed(rec["reading"]) / g - w * E[a]) < s.ERR
            for k in NEW["tours"]:
                z = 0
                for e in pairwise(TOURS[k] + TOURS[k][:1]):
                    a, w = addresses[e]
                    z -= w * E[a]
                assert abs(r[o, k] - z) < 6 * s.ERR
                if k == 8:
                    if j < 3:
                        assert abs(z) < 1e-14
                    else:
                        assert (
                            est["third_kick_forecast"][0]
                            < z
                            < est["third_kick_forecast"][1]
                        )
            F -= C.T @ E / 3
            E += C @ (F / areas) / 3


def test_bridge_ratios():
    chi = 1 / 108
    g = pi / 4
    angle = hypot(g, chi / 2)
    p = (g * sin(angle) / angle) ** 2
    duration = chi / (2 * atanh(1 - p))
    for est, offset in zip(OUT["estimates"], [13, 23], strict=True):
        bot, top = est["offset_in_intervals"]
        assert offset - 0.02 < bot < offset < top < offset + 0.02
        assert est["wrong_pair_margin"] > 0.01208
        for lo, hi in est["field_phase_by_interval"]:
            assert lo < chi < hi
        for lo, hi in est["ratio"]:
            assert 0.99902 < lo < 1 < hi < 1.00097
        for key in ["through_third", "reverse_through_third"]:
            a, b = est[key]
            assert 0.0252828 <= a < 3 * duration < b <= 0.0252856
        lo, hi = est["changed_ratio"][1]
        assert 1.9982 < lo < 2 < hi < 2.0018
        assert max(h["residual"] for link in est["held"] for h in link) < 1.76e-6
    assert OUT["shared_modular"][0] < duration < OUT["shared_modular"][1]


def test_field_only_and_shuffle():
    old, new = deepcopy(OLD["receivers"][0]), deepcopy(NEW["receivers"][0])
    old["series"].reverse()
    new["series"] = new["series"][1:] + new["series"][:1]
    assert compare(old, new)["ratio"] == OUT["estimates"][0]["ratio"]
    # No clock counts or reserved lap counts survive in this view.
    for s0 in old["series"]:
        del s0["clock"]
        for k in [7, 8]:
            s0["circuits"][k] = None
    for shot in new["series"]:
        del shot["clock"], shot["changed"]
        shot["taps"] = [
            r for r in shot["taps"] if s.rows(TOURS, r["edge"])[[0, 6]].any()
        ]
    u = s.rows(TOURS, HOMES)
    first, y = s.old_signs(u, old["series"])
    t, r = s.reverse(TOURS, u, new)
    _, _, prices, _ = s.match(first, y, r, t)
    assert s.intersects(prices).report() == OUT["estimates"][0]["field_phase"]


def test_extra_wait_or_changed_strength():
    new = deepcopy(NEW["receivers"][0])
    for row in new["series"]:
        row["clock"] = row["changed"]
    with pytest.raises(ValueError, match="Clock mismatch"):
        compare(OLD["receivers"][0], new)
    new = deepcopy(NEW["receivers"][0])
    new["strength"]["counts"] = NEW["receivers"][1]["strength"]["counts"]
    with pytest.raises(ValueError, match="Clock mismatch"):
        compare(OLD["receivers"][0], new)


def test_missing_data_and_delayed_sign():
    old = deepcopy(OLD["receivers"][0])
    old["series"].pop(OUT["estimates"][0]["old_order"][1])
    with pytest.raises(ValueError, match="Ambiguous predecessor"):
        compare(old, NEW["receivers"][0])
    old = deepcopy(OLD["receivers"][0])
    old["series"][OUT["estimates"][0]["old_order"][3]]["circuits"][8].reverse()
    with pytest.raises(ValueError, match="Delayed response"):
        compare(old, NEW["receivers"][0])
    new = deepcopy(NEW["receivers"][0])
    rec = new["series"][0]["taps"]
    rec.pop(next(j for j, x in enumerate(rec) if s.rows(TOURS, x["edge"])[0]))
    with pytest.raises(ValueError, match="Incomplete"):
        compare(OLD["receivers"][0], new)
