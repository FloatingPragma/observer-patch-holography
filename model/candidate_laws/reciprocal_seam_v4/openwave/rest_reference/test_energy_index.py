"""Offline coverage, counterexamples, independently checked fresh releases."""

from hashlib import sha256
import json
from math import isclose, pi, sqrt

import numpy as np
import pytest

from ...dynamics import Sector
from . import energy_build as build
from . import energy_contacts as cache
from . import energy_index as m
from .eligible import HERE


def test_full_overlay():
    c = m.Catalogue()
    source = json.loads((HERE / "arrivals.json").read_bytes())
    offset = 0
    decoded = {}
    for key, g in c.groups.items():
        assert g["byte_offset"] == offset
        blob = c.blob[offset : offset + g["bytes"]]
        assert sha256(blob).hexdigest() == g["sha256"]
        offset += len(blob)
        if key in c.releases:
            continue
        n, s = g["count"], g["size"]
        bits = np.unpackbits(np.frombuffer(blob, "u1"), bitorder="little")
        assert not bits[n * s :].any()
        bits = bits[: n * s].reshape(n, s)
        assert (
            np.bincount(bits.sum(axis=1, dtype=np.int32), minlength=s + 1).tolist()
            == g["by_moved"]
        )
        for i in {1, 2, n // 2, n, 65536, 65537}:
            if 1 <= i <= n:
                assert m.decode(c.blob, g, i) == sum(
                    int(x) << j for j, x in enumerate(bits[i - 1])
                )
        decoded[key] = bits
    assert offset == len(c.blob) == c.meta["bytes"]
    stats = c.meta["statistics"]
    assert len(decoded) == 104 and len(c.releases) == 6
    assert stats == m.statistics(c.groups)
    assert [
        stats[k]
        for k in (
            "footprints",
            "strict_members",
            "nonzero",
            "mixed",
            "balanced",
            "releases",
            "without_complete_shape",
        )
    ] == [11435610, 12498174, 6246574, 505949, 442178, 164592, 41]
    assert 0.6929 < stats["fraction_removed"] < 0.6931
    assert (
        sha256(
            b"".join(rows[:, 5:].tobytes() for rows in c.releases.values())
        ).hexdigest()
        == source["binary_sha256"]
    )
    assert (
        len(np.unique(np.concatenate([a[:, [0, 3, 4]] for a in c.releases.values()])))
        == 493776
    )
    for k, rows in c.releases.items():
        g = c.groups[k]
        assert np.all(rows[1:, 0] > rows[:-1, 0])
        no = rows[:, 1] == 0
        assert np.array_equal(no, rows[:, 2] == 0)
        assert no.sum() == g["without_complete_shape"]
        for tag in np.unique(rows[~no, 1] >> 24):
            hits = rows[(rows[:, 1] >> 24) == tag]
            bits = decoded["shape/" + str(int(tag))]
            j = hits[:, 1] % (1 << 24)
            assert np.all(j > 0) and np.all(hits[:, 2] > 0)
            assert np.all(bits[j - 1, hits[:, 2] - 1] == bool(g["write_AH"]))
        for p in g["panels"].values():
            a, b = p["minimum_mean_interval"]
            assert 0.39 < p["location_only_lower"] < 1.43711 < a <= b < a + 0.0001
    for f, h in c.meta["files"].items():
        p = HERE.parent / "row_02" / f if f == "launch_floor.json" else HERE / f
        assert sha256(p.read_bytes()).hexdigest() == h


def test_issuer_and_boundary():
    c = m.Catalogue()
    a = c.issuer(1442341204)
    assert a == c.lookup("release/0", 4967)
    assert a["owners_A_H_B"] == [1442341204, 1442341236, 1442341207]
    assert a["observer_0_initial_reports"] == [[6785, 0, 0], [6784, 0, 2], [6786, 0, 0]]
    assert a["absolute_rest_energy"] is None and a["species"] is None
    assert a["shape"] == dict(group="shape/1", entry=2532980)
    reverse = c.lookup(**a["shape"])
    assert reverse["outcomes"] == ["UL"]
    assert reverse["releases"] == [
        dict(group="release/0", entry=4967, issuer=1442341204, member=1)
    ]
    outside = c.lookup("release/0", 9887)
    assert (
        outside["shape"] is None and outside["observer_0_initial_reports"] == [None] * 3
    )
    assert len(outside["two_link"]) == 2
    assert c.lookup("shape/2", 2)["outcomes"] == ["LU", "UL"]
    with pytest.raises(ValueError):
        c.issuer(0)
    for k, v in [
        ("shape/1", 0),
        ("release/6", 1),
        ("shape/105", 2),
        ("strict/0", 6253199),
        ("quiet", -1),
    ]:
        with pytest.raises(ValueError):
            c.lookup(k, v)


def test_duration_lookup_and_source_guards():
    c = m.Catalogue()
    index = (HERE / "energy_index.json").read_bytes()
    study = json.loads((HERE.parent / "consensus/lapse.json").read_bytes())
    for key, rows in c.releases.items():
        for i in (1, len(rows)):
            r = c.lookup(key, i)
            assert r["absolute_rest_energy"] is None
            assert len(r["two_link"]) == 2
            for name, data in r["two_link"].items():
                a, b = data["conserved_duration_excess_interval"]
                assert 0 < a < b < a + 0.0005
                assert data["sweep_generator_distance_lower"] > 0.12857
                p = data["return_probability"]
                order = data["neutral_order"]
                assert order["count"] == (4 if key == "release/1" else 3)
                assert abs(order["sharp_minus_even"]) > 0.01293
                assert abs(order["sharp"] - (order["even"] + order["odd"]) / 2) < 1e-13
                assert abs(order["inferred_odd_weight"] - 0.5) < 1e-12
                prices = data["order_duration"]
                assert prices["contrast_lower"] > 0.22044
                assert prices["even"] + prices["radius"] < 0.762
                assert prices["odd"] - prices["radius"] > 0.912
                assert prices["charge_to_duration_radius"] < 0.00175
                assert prices["units"] == "radians per continuing count of A"
                action = data["bounded_sweep"]
                assert set(action) == {"sharp", "plus", "minus"}
                for item in action.values():
                    assert (
                        abs(item["lower_at_A_count_10"] - item["observed_fraction"])
                        <= item["frequency_radius"]
                    )
                assert (
                    abs(
                        action["plus"]["lower_at_A_count_10"]
                        - action["minus"]["lower_at_A_count_10"]
                    )
                    > 0.028
                )
                h = study["panels"][name]
                assert (
                    abs(p["lower_home_count_2"] - h["home_record"])
                    < p["lower_home_radius"]
                )
                assert (
                    abs(p["full_arrangement_count_18"] - h["held_sharp_9"])
                    < p["full_arrangement_radius"]
                )
    p = c.issuer(1442341204)["two_link"]["panel_00"]
    assert p["conserved_duration_excess_interval"][1] < p["minimum_mean_interval"][0]
    with pytest.raises(ValueError, match="duration source"):
        m.duration_panels(index + b" ", c.groups, study)
    with pytest.raises(ValueError, match="order calibration"):
        m.add_duration_calibration(
            c.two_link,
            json.loads((HERE / "order_duration.json").read_bytes()),
            b"wrong",
            b"wrong",
        )
    order = json.loads((HERE / "neutral_order.json").read_bytes())
    order["panels"]["panel_00"]["gate_reference"] = -1
    with pytest.raises(ValueError, match="neutral setting"):
        m.add_neutral_comparison(c.two_link, order, c.meta)
    order["eligible_sha256"] = "wrong"
    with pytest.raises(ValueError, match="neutral source"):
        m.add_neutral_comparison(c.two_link, order, c.meta)
    action = json.loads((HERE.parent / "consensus/three_way.json").read_bytes())
    with pytest.raises(ValueError, match="sweep source"):
        m.add_sweep_comparison(c.two_link, action, b"mismatch")
    study["groups"]["release/0"]["panels"].reverse()
    with pytest.raises(ValueError, match="duration coverage"):
        m.duration_panels(index, c.groups, study)


def test_charge_energy_settings_and_provenance():
    c = m.Catalogue()
    timing = (HERE.parent / "consensus/lapse.json").read_bytes()
    study = json.loads((HERE / "charge_energy.json").read_bytes())
    for group, releases in c.releases.items():
        for entry in (1, len(releases)):
            lookup = c.lookup(group, entry)
            assert lookup["absolute_rest_energy"] is None
            for name, data in lookup["two_link"].items():
                q = data["charge_energy"]
                row = study["panels"][name]
                assert q["units"] == "radians per continuing count of A"
                assert row["setting"]["gate_reference"] == data["gate_reference"]
                assert q["sharp_excess"] == row["trials"]["sharp"]["excess"]
                assert q["per_rate_error"] == 1e-5
                assert q["excess_radius"] < 0.00247
                assert list(q["rates"].values()) == row["trials"]["sharp"]["rates"]
                assert (
                    abs(q["held_no_yes_5"] - q["simulated_no_yes_5"])
                    <= q["held_radius"]
                    < 0.000081
                )
                assert (
                    q["low_duration_gap"] - q["gap_radius"]
                    > data["stationary_gap"] / 2 + 0.061
                )
                lo, hi = data["conserved_duration_excess_interval"]
                assert lo < 2 * q["sharp_excess"] < hi
    for key in study["inputs"]:
        old = study["inputs"][key]
        study["inputs"][key] = "wrong"
        with pytest.raises(ValueError, match="charge energy source"):
            m.add_charge_energy(c.two_link, study, timing, c.meta)
        study["inputs"][key] = old
    # Same beat frequency but a different lower placement and A-H write.
    assert (
        study["panels"]["panel_00"]["phase_gap_per_sweep"]
        == study["panels"]["panel_02"]["phase_gap_per_sweep"]
    )
    study["panels"]["panel_00"] = study["panels"]["panel_02"]
    with pytest.raises(ValueError, match="charge energy setting"):
        m.add_charge_energy(c.two_link, study, timing, c.meta)


def test_stationary_transition_control():
    c = m.Catalogue()
    study = json.loads((HERE / "transition_clock.json").read_bytes())
    charge = (HERE / "charge_energy.json").read_bytes()
    for group in c.two_link.values():
        for panel in group.values():
            control = panel["transition_control"]
            assert control["port_radius"] < 0.0008
            rows = {r["sweeps"]: r for r in control["comparisons"]}
            assert set(rows) == {1, 22, 23}
            for n, r in rows.items():
                assert abs(r["plus"] - r["minus"] - r["phase_contrast"]) < 1e-8
                assert r["phase_contrast"] - r["duration_contrast"] > 0.0117
                if n > 1:
                    assert r["duration_contrast"] < 0 < r["phase_contrast"]
    with pytest.raises(ValueError, match="transition source"):
        m.add_transition(c.two_link, study, b"other calibration", c.meta)
    study["panels"]["panel_00"] = study["panels"]["panel_01"]
    with pytest.raises(ValueError, match="transition setting"):
        m.add_transition(c.two_link, study, charge, c.meta)


def test_common_field_floor_and_countercontrol():
    c = m.Catalogue()
    for s in range(1, 8):
        for k in range(s + 1):
            p = m.profile(s, k)
            assert p == c.meta["profiles"][f"{s}/{k}"]
            floor = p["same_integer_field_infimum"]
            costs = {f: m.total(s, k, f) for f in range(-128, 129)}
            if k in (0, s):
                assert floor == 0 and p["minimizing_fields"] == []
                assert m.total(s, k, 10**6 if k == 0 else -(10**6)) < 0.001
            else:
                assert floor >= pi / 2 * sqrt(k * (s - k)) - 1e-12
                assert isclose(min(costs.values()), floor, abs_tol=1e-12)
                assert [f for f, v in costs.items() if abs(v - floor) < 1e-12] == p[
                    "minimizing_fields"
                ]
    assert m.profile(2, 1)["minimizing_fields"] == [-2, -1]
    # Releasing two opposite outcomes at unrelated fields defeats the shared floor.
    assert m.total(1, 0, 108) + m.total(1, 1, -108) < 0.21


def test_faces_and_multiple_members():
    root = build.components(np.array([6, 1, 5, 3, 2, 4]), np.array([0, 5, 4, 5, 7, 8]))
    assert root.tolist() == [0, 1, 1, 1, 4, 1]
    size = np.bincount(root, minlength=6)
    masks, ranks = build.masks(
        root, size, np.array([0, 1, 0, 1, 1, 1], dtype="u1"), size > 0
    )
    assert masks[[0, 1, 4]].tolist() == [0, 13, 1] and ranks.tolist() == [
        0,
        0,
        1,
        2,
        0,
        3,
    ]
    with pytest.raises(ValueError):
        build.components(np.array([2]), np.array([2]))


def test_every_charge_and_load_prediction_against_native_release():
    for i, a in enumerate("VCCCUL"):
        for j, b in enumerate("VCCCUL"):
            d = m.by_labels(a + b)
            for f in (-1, 0):
                sector = Sector(((0, 1),), {0: i, 1: j}, (f,))
                h = sector.hamiltonian
                values = np.linalg.eigvalsh(h)
                excess = h[0, 0] - values[0]
                if a + b == "CC":
                    assert isclose(
                        excess,
                        d["sharp_product_alternatives"][int(i != j)],
                        abs_tol=1e-12,
                    )
                elif i == j:
                    assert excess == d["one_word_excess"] == 0
                else:
                    test = d["pair"]
                    p = test if not test["delta"] else test["release_field"][str(f)]
                    assert abs(p["gap"] - np.ptp(values)) < 1e-12
                    assert abs(p["excess"] - excess) < 1e-12
                    assert (
                        abs(
                            np.linalg.norm(h[:, 0] - h[0, 0] * sector.launch())
                            - test["sharp_sd"]
                        )
                        < 1e-12
                    )
                    for t in (1, 2):
                        expected = abs(sector.evolve(t)[1]) ** 2
                        assert abs(expected - p["p" + str(t)]) < 1e-12
    assert "pair" not in m.by_labels("UD")


def test_local_index_and_portable_fallback(monkeypatch, tmp_path):
    cache.validate(json.loads(cache.RECEIPT.read_bytes()))
    inputs = np.tile(np.arange(25, dtype="u1"), 3)
    data = cache.pack(inputs)
    for i, v in enumerate(inputs):
        assert (int.from_bytes(data, "little") >> (5 * i)) & 31 == v
    if cache.PATH.exists():
        assert m.contact("quiet", 2)["pair"]["excess"] == pi / 4
        assert m.contact("quiet", 6)["sharp_product_alternatives"] == [0, pi / 4]
    monkeypatch.setattr(cache, "PATH", tmp_path / "missing.bin")
    assert "reason" in m.contact("quiet", 2)
    c = m.Catalogue()
    for group, n in m.contacts.COUNTS.items():
        for i in (1, n):
            r = c.lookup(group, i)
            assert r["absolute_rest_energy"] is None
            assert ("pair" in r) != ("reason" in r)
    assert m.contact("strict/-3", 1)["pair"] == m.contact("strict/3", 1)["pair"]


def test_stationary_switch():
    c = m.Catalogue()
    study = json.loads((HERE / "switch_action.json").read_bytes())
    clock = (HERE / "transition_clock.json").read_bytes()
    charge = (HERE / "charge_energy.json").read_bytes()
    compared = {
        k: panel["stationary_switch"]
        for group in c.two_link.values()
        for k, panel in group.items()
    }
    assert len(compared) == 12
    assert sum(len(rows) for rows in c.releases.values()) == 164592
    first = c.issuer(1442341204)["two_link"]["panel_00"]["stationary_switch"]
    assert first == compared["panel_00"]
    assert np.isclose(first["first_switch_even"], 0.0025782, rtol=0, atol=1e-7)
    assert np.isclose(first["first_switch_odd"], -0.1793096, rtol=0, atol=1e-7)
    for key in ("first_switch_even", "first_switch_odd"):
        assert abs(first[key] + compared["panel_10"][key]) < 1e-12
        assert abs(compared["panel_06"][key]) < 1e-12
    assert abs(compared["panel_06"]["phase_minus_duration_per_sweep"]) > 0.14
    with pytest.raises(ValueError, match="switch source"):
        m.add_switch(c.two_link, study, charge, b"wrong timing", c.meta)
    panel = study["panels"]["panel_00"]
    panel["odd"], panel["even"] = panel["even"], panel["odd"]
    with pytest.raises(ValueError, match="switch setting"):
        m.add_switch(c.two_link, study, charge, clock, c.meta)
    panel["odd"], panel["even"] = panel["even"], panel["odd"]
    study["panels"]["panel_00"]["even"]["work"] += 0.1
    with pytest.raises(ValueError, match="switch work"):
        m.add_switch(c.two_link, study, charge, clock, c.meta)
    study["panels"]["panel_00"] = study["panels"]["panel_10"]
    with pytest.raises(ValueError, match="switch setting"):
        m.add_switch(c.two_link, study, charge, clock, c.meta)


def test_charge_lift():
    c = m.Catalogue()
    panels = {name: d for g in c.two_link.values() for name, d in g.items()}
    assert len(panels) == 12
    assert sum(len(v) for v in c.releases.values()) == 164592
    for name, rows in c.releases.items():
        for i in (0, len(rows) // 2, len(rows) - 1):
            by_id = c.issuer(int(rows[i, 0]))["two_link"]
            assert len(by_id) == 2 and by_id == c.two_link[name]
    for data in panels.values():
        x = data["charge_lift"]
        assert x["absolute_rest_energy"] is None
        assert x["line_excesses"][0] == 0
        assert abs(x["line_excesses"][3] - data["stationary_gap"]) < 1e-10
        for start in (0, 3):
            assert np.all(
                np.diff(x["line_excesses"][start : start + 3]) > x["line_excess_radius"]
            )
        a, b = data["bounded_sweep"]["sharp"]["excess_interval"]
        assert a - x["excess_radius"] <= x["sharp_excess"] <= b + x["excess_radius"]
    study = json.loads((HERE / "charge_lift.json").read_bytes())
    switch = (HERE / "switch_action.json").read_bytes()
    charge = (HERE / "charge_energy.json").read_bytes()
    with pytest.raises(ValueError, match="charge lift source"):
        m.add_lift(c.two_link, study, charge, b"other control", c.meta)
    study["panels"]["panel_00"]["phase_per_sweep"][3] += 0.1
    with pytest.raises(ValueError, match="charge lift setting"):
        m.add_lift(c.two_link, study, charge, switch, c.meta)


def test_paired_prices():
    """Enclose the difference using one shared bank of charge histories."""
    from fractions import Fraction

    c = m.Catalogue()
    charge = json.loads((HERE / "charge_energy.json").read_bytes())
    lift = json.loads((HERE / "charge_lift.json").read_bytes())
    rational = np.vectorize(Fraction, otypes=[object])
    err = 2 * Fraction(charge["per_rate_error"]) + 2 * (
        Fraction("0.17") ** 10 + Fraction("1e-10")
    )
    paired, separate, negative = set(), set(), set()
    for group in c.two_link.values():
        for key, data in group.items():
            x = data["charge_lift"]
            r = charge["panels"][key]
            a = lift["panels"][key]
            # Solve the transposed system exactly on the stored binary inputs.
            q, p = rational(a["phase_per_sweep"]), rational(r["duration_per_count"])
            dq, dp = Fraction(a["phase_radius"]), Fraction(r["duration_radius"])
            assert min(q[1:]) - q[0] > 2 * dq and min(p[1:]) - p[0] > 2 * dp
            assert x["line_excesses"] == list(map(float, q - q[0]))
            assert x["excess_radius"] == a["excess_radius"]
            assert data["charge_energy"]["excess_radius"] == r["excess_radius"]
            diff = q - q[0] - 2 * (p - p[0])
            response = rational(np.vstack([np.ones(6), r["response"][:5]]))
            aug = np.column_stack([response.T, diff])
            for i in range(6):
                aug[i] /= aug[i, i]
                for j in range(6):
                    if j != i:
                        aug[j] -= aug[j, i] * aug[i]
            weights = aug[:, 6]
            assert np.all(weights @ response == diff)
            exact = weights @ rational([1, *r["trials"]["sharp"]["rates"]])
            delta = Fraction(x["sweep_minus_duration_excess"])
            rad = Fraction(x["paired_radius"])
            budget = sum(abs(weights[1:])) * err + 4 * dp + 2 * dq
            assert budget + abs(exact - delta) < rad < Fraction("0.000969")
            assert abs(delta) > rad + Fraction("0.00081")
            paired.add(key)
            inferred = diff @ rational(r["trials"]["sharp"]["populations"])
            assert abs(delta - inferred) < Fraction("1e-11")
            # Compare with separate source prices without the measured inverse.
            lo, hi = data["conserved_duration_excess_interval"]
            assert (
                a["trials"]["sharp"]["direct"] - hi - rad
                < delta
                < a["trials"]["sharp"]["direct"] - lo + rad
            )
            if delta < 0:
                negative.add(key)
            # Control: propagate two independently reported excess intervals.
            apart = Fraction(a["trials"]["sharp"]["excess"]) - 2 * Fraction(
                r["trials"]["sharp"]["excess"]
            )
            assert abs(apart - delta) < Fraction("1e-10")
            if abs(apart) > Fraction(a["excess_radius"]) + 2 * Fraction(
                r["excess_radius"]
            ):
                separate.add(key)
    assert paired == set(charge["panels"]) == set(lift["panels"]) and len(paired) == 12
    assert separate == {"panel_00", "panel_02", "panel_04", "panel_10"}
    assert negative == {"panel_06", "panel_07"}
