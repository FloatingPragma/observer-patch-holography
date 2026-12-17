"""Independent stencil check on the full field, discriminating controls and replay."""

import json
from copy import deepcopy
from itertools import pairwise

import networkx as nx
import numpy as np
import pytest

from . import tap_address as a
from . import tap_join as join
from . import tap_records as rec
from . import tap_track as tr


def pullback(c, counts, idx, weights, m):
    # Push the scalar weights backwards through the original first-order
    # field equations. Check ALL link and face inputs, including static E.
    g = np.array([2 * pow(3 * k, -1, m) % m for k in counts], dtype=object)
    u = np.zeros(len(c), dtype=object)
    v = np.zeros(len(g), dtype=object)
    i, j = np.nonzero(c)
    signs = c[i, j].astype(object)
    for w in reversed(weights):
        q = np.zeros_like(v)
        np.add.at(q, j, signs * u[i])
        v = (v + g * q) % m
        np.add.at(u, i, -signs * v[j])
        u[idx] += w
        u %= m
    return u, v


def test_whole_field_stencil_and_bridge_fibres():
    data = json.loads(a.SAVE.read_bytes())
    assert a.make() == data
    for level, sites, unique, bits in [(1, 76, 73, 2), (2, 291, 270, 3)]:
        cert = data["levels"][level - 1]
        row, links, b, c, groups = a.component(level)
        m = cert["modulus"]
        assert (cert["classes"], cert["unique"], cert["bits"]) == (sites, unique, bits)
        phi = np.array(
            [cert["potential"][str(i)] for i in sorted(nx.Graph(links))], dtype=object
        )
        expected = (b @ phi) % m
        for receiver in cert["taps"]:
            k = links.index(tuple(receiver["link"]))
            weights = receiver["electric_weights"]
            assert len(weights) == 2 * len(c[0]) - 1
            u, v = pullback(c, row["corners"], k, weights, m)
            np.testing.assert_array_equal(u, expected)
            np.testing.assert_array_equal(v, 0)
            # A single wrong terminal weight cannot pass the identity.
            altered = weights.copy()
            altered[0] += 1
            bad, _ = pullback(c, row["corners"], k, altered, m)
            assert np.any(bad != expected)
        # Verify separation and equality separately for ALL pairs.
        group = {i: g[0] for g in groups for i in g}
        same = np.array([group[i] for i in sorted(group)])
        np.testing.assert_array_equal(phi[:, None] == phi, same[:, None] == same)
        bridge = next(i for i, r in enumerate(c) if not r.any())
        with pytest.raises(ValueError, match="pivot"):
            a.unit_solve(a.observation(c, row["corners"], bridge, m).T, cert["beta"], m)


def test_indistinguishable_endings_and_sharp_bits():
    data = json.loads(tr.INPUT.read_bytes())
    assert rec.make() == data
    assert len(data["cut_sets"]) == 3
    sequences = [data["trials"][k] for k in rec.KEYS[1:]]
    assert len({tuple(v["shared_bits"][-1]) for v in sequences}) == 5
    for v in sequences:
        assert v["receivers"] == sequences[0]["receivers"]
    report = tr.make()
    old = json.loads((a.HERE / "tap_track.json").read_bytes())
    assert report["receivers"] == old["receivers"]
    for t in report["receivers"]:
        assert t["control"]["comparisons"] == 1425
        assert t["control"]["sufficient_lags"] == 16
        assert (
            t["control"]["preceding_gap"]
            < 2 * tr.MATCH / tr.SCALE
            < t["control"]["gap_at_cut"]
        )
        for k, route in zip(rec.KEYS, rec.ROUTES, strict=True):
            x = t["cases"][k]
            assert x["with_cuts"] == list(route)
            assert route[-1] in x["exact_end"]
            assert abs(x["predicted_late"] - x["measured_late"]) < 0.00005
    for k, v in report["tracks"].items():
        assert (
            v["least_motion_singular"] > 0.053
            and v["position_error"] < 1e-10
            and v["velocity_error"] < 1e-10
        )
        assert v["all_singletons"] == (k == rec.KEYS[0])
        np.testing.assert_allclose(
            v["first_positions"], old["tracks"][k]["first_positions"], atol=1e-10
        )
    with pytest.raises(ValueError, match="Cut"):
        tr.resolve([152], [[1, 1, 1]], {152: [152, 153, 288, 290, 291]})


def test_float_replay_all_three_calendars():
    row, links, _, c, _ = a.component(2)
    sensors = [links.index(k) for k in a.TAPS[2]]
    # Original B and E variables, direct forward propagation. No scaled
    # flux, residue or stationwise electric recurrence is used here.
    k = np.array(row["corners"])
    for charge, path in [(1, rec.SHORT), (1, rec.ROUTES[-1]), (-3, join.ROUTE)]:
        e = np.zeros(len(c))
        f = np.zeros(len(k))
        received = []
        for t in range(len(path) - 1 + 188):
            if t < len(path) - 1:
                i, j = path[t : t + 2]
                if i != j:
                    e[links.index(tuple(sorted((i, j))))] += charge * (
                        1 if i > j else -1
                    )
            f = f - 2 * (c.T @ e) / k
            e = e + c @ f / 3
            if t >= len(path) - 2:
                received.append(e[sensors])
        if charge == 1:
            r = json.loads(tr.INPUT.read_bytes())["trials"][
                rec.KEYS[rec.ROUTES.index(path)]
            ]
            for j, panel in enumerate(r["receivers"]):
                np.testing.assert_allclose(
                    np.array(received)[:66, j],
                    np.array(panel["scores"][-1]) / rec.SCALE,
                    atol=0.000051,
                    rtol=0,
                )
                assert abs(received[rec.LATE][j] - panel["held"] / rec.SCALE) < 0.000051
        else:
            raw = json.loads(join.INPUT.read_bytes())
            for j, panel in enumerate(raw["readings"]):
                for name, n in join.end_records.NAMES[panel["home"]].items():
                    assert (
                        abs(
                            received[4 * n][j]
                            - panel["marks"][str(name)] / raw["precision"]
                        )
                        < 0.000051
                    )


def test_order_and_late_controls():
    raw = json.loads(tr.INPUT.read_bytes())
    cert = json.loads(a.SAVE.read_bytes())["levels"][1]
    component = a.component(2)
    for setting in ("late", "order"):
        changed = deepcopy(raw)
        panel = changed["trials"][rec.KEYS[0]]["receivers"][0]
        if setting == "late":
            panel["held"] += 30
        else:
            panel["scores"][1], panel["scores"][2] = (
                panel["scores"][2],
                panel["scores"][1],
            )
        with pytest.raises(ValueError, match="Late prediction|incompatible electric"):
            tr.decode(changed, cert, 0, component)


def test_clock_and_wrong_alignment():
    raw = json.loads(join.INPUT.read_bytes())
    assert raw == join.readings()
    pair = join.make()
    saved = json.loads((a.HERE / "tap_join.json").read_bytes())
    for p, ref in zip(pair["teams"], saved["teams"], strict=True):
        assert p["entrance"] == [155, 153]
        assert p["field_writes"] == ref["field_writes"] and sorted(
            p["field_writes"].values()
        ) == [0, 4, 12, 16]
        assert p["gap"] > 2 * p["radius"]
        assert p["field_writes_per_sweep"] == 4
        assert (
            7.145
            < p["modular_units_per_field_write"][0]
            < p["modular_units_per_field_write"][1]
            < 7.179
        )
        np.testing.assert_allclose(
            p["velocity_per_field_write"], ref["velocity_per_field_write"], atol=1e-9
        )
        changed = p["field_writes"].copy()
        next_key = next(key for key in changed if changed[key] == 4)
        changed[next_key] += 1
        with pytest.raises(ValueError, match="cadence"):
            join.compare(changed, p["material_sweeps"])
    row, links, b, c, _ = a.component(2)
    assert len(join.ROUTE) == 16 and row["level"] == 2
    # Each internal cut carries the stationary colour's one unit. The
    # moving lower follows only links outside these cuts before release.
    path = {tuple(sorted(edge)) for edge in pairwise(join.ROUTE)}
    for edge in pairwise(a.registration.GUIDE):
        i = links.index(tuple(sorted(edge)))
        assert not c[i].any() and links[i] not in path and b[i].sum() == 0
    assert set(join.ROUTE).isdisjoint({146, 159, 152})
