"""Control the interior and exterior reconstructions independently."""

from fractions import Fraction as Q

import numpy as np
import pytest

from . import inner_inverse as inv
from . import inner_plan as ip
from . import outer_echo as oe
from .outer_check import read


def test_frozen_plan_and_two_way_readout():
    assert ip.make() == read("inner_plan")
    report = inv.make()
    assert report == read("inner_inverse")
    for n, r in enumerate(report["checks"]):
        for h in "PW":
            fields = r["early"][h]
            assert fields["split"]["outside"] == 0
            assert fields["split"]["relative"] < 0.016
            assert fields["instant"]["outside"] >= 60
            assert (fields["no_source"]["outside"] > 0) == (n == 0)
            assert r["reverse"][h]["relative"] < 0.0024
            assert r["reverse"][h]["worst"] < 6e-7


def test_inner_reader_needs_no_order_key(monkeypatch):
    blank, last, records = map(read, ("inner_pilots", "inner_last", "inner_returns"))
    expected = read("inner_inverse")["checks"]

    def forbid(*args, **kwargs):
        raise AssertionError("An interior reader cannot consult another record")

    monkeypatch.setattr(inv, "read", forbid)
    for i, tape in enumerate(records["records"]):
        result = inv.decode(blank, last, tape, last["records"][i])
        assert result == expected[i]["inner"]
        assert result["sets"] == ([[2], [2]] if i == 0 else [[2, 3, 4], [3]])
        assert max(result["defects"]) < 0.006
        assert result["early_rank"] == 17 - i
        assert abs(result["x"][-1] - 0.5) < result["radii"][-1] < 0.00131


def test_local_calibration_matches_the_independent_face_trace():
    cfg = read("phase_chart")["support"]
    data = read("inner_inverse")
    direct = read("outer_check")
    for i, result in enumerate(data["checks"]):
        lab = result["inner"]["contact"]
        assert (
            max(abs(np.array(lab["gains"]) - 1 / (3 * np.array(cfg["areas"][:6]))))
            < 24 * ip.EPS
        )
        for (link, a, b), row in zip(cfg["links"], lab["incidence"], strict=True):
            assert row[a] == 1 and row[b] == -1
            for n, est in enumerate(lab["crossed"], 1):
                k = oe.EDGES.index(link)
                value = (
                    direct["passages"][i]["crossed"][link]
                    if result["inner"]["order"][k] == n
                    else 0
                )
                assert abs(est[k] - value) < lab["radii"][n - 1][k]
        assert 0.031 < lab["min_transfer"] and lab["max_error"] < 0.000011


def test_prefix_rank_over_the_rationals():
    # Block triangular proof. In the visit group the Q block on the
    # electric ports is -I. Fluxes see only J, with distinct pivot faces.
    # The extra early strict vector at visit five also has face 5.
    cfg = read("phase_chart")["support"]
    links = {s: (a, b) for s, a, b in cfg["links"]}
    impulse = inv.impulse()
    assert impulse[3][5] == Q(7, 2916)
    assert impulse[3][11] == Q(1, 81)
    assert impulse[3][13] == Q(5, 486)
    for reply in read("inner_inverse")["checks"]:
        obs = reply["inner"]
        for t in range(1, 6):
            faces = []
            for slot, s in zip(obs["order"], oe.EDGES, strict=True):
                if slot == t:
                    faces.extend(links[s])
            # PW and VX share face 2 but have independent pivots at 0 and 4.
            active = [
                links[s]
                for slot, s in zip(obs["order"], oe.EDGES, strict=True)
                if slot == t
            ]
            assert all(any(faces.count(f) == 1 for f in link) for link in active)
            if t == 3:
                assert faces.count(2) == 2 and faces.count(0) == faces.count(4) == 1
            if t == 5:
                assert 5 not in faces
        if obs["cut"] == 3:
            assert all(v == 0 for row in impulse[:3] for v in row)
            # Even an exactly known prefix and all 16 currents leave
            # a unit source difference invisible. The single row resolves it.
            assert Q(1, 2) * impulse[3][11] == Q(1, 162)


def test_separate_pulse_comparison_and_missed_intervals():
    rows = read("inner_inverse")["checks"]
    assert abs(rows[0]["difference"][-1][11] - 1 / 162) < 2 * ip.EPS
    assert np.max(abs(np.array(rows[0]["difference"])[:4])) < 2 * ip.EPS
    assert np.max(abs(np.array(rows[1]["difference"]))) < 2 * ip.EPS
    with pytest.raises(ValueError, match="Rank"):
        inv.fit(np.zeros((70, 17), object), np.zeros(70, object))
    pilot = read("inner_pilots")
    pilot["pilots"]["K"] = pilot["pilots"]["P"]
    with pytest.raises(ValueError, match="Face"):
        inv.contacts(pilot, read("inner_returns")["records"][0])


def test_two_exterior_receivers_use_distinct_calibrations():
    plan = read("inner_plan")
    obs = read("outer_echo")
    held = {k: ip.means(v) for k, v in read("inner_pilots")["pilots"].items()}
    for n in (0, 1):
        reports = []
        for home in "PW":
            own = ip.predict(held, obs["surveys"][home][n])
            assert own == plan["records"][home][n]
            reports.append(own["split"])
        x, y = reports
        err = abs(np.array(x["prediction"]) - y["prediction"])
        assert np.max(err) > 0 and np.all(
            err < np.array(x["allowance"]) + y["allowance"]
        )
