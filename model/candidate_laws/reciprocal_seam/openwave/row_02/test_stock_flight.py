import sympy as sp
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02 import stock_flight as flight


def test_named_receivers_keep_every_outcome():
    result = flight.run()
    assert (result["source"], result["reference"], result["remote"], result["enrolled_distance"]) == (177, 188, 163, 2)
    assert result["exchange_route_depth_sender_receiver"] == [[31, 177, 162], [32, 162, 163]]
    panels = result["panels"]
    assert [(panels[arm]["home"]["opposite"], panels[arm]["away"]["opposite"])
            for arm in ("restore", "swap", "product")] == [(39, 11), (8, 39), (16, 13)]
    for arm in panels.values():
        for panel in arm.values():
            assert all(sum(map(sum, joint)) == 13 for joint in panel["sign_counts"].values())


def test_flagged_outputs_and_symmetric_boundary():
    rows = {site: {"panel_"+axis: symbols*13 for axis in "XYZ"}
            for site, symbols in enumerate(["-", "+", "."])}
    assert flight.signs(rows, "panel", 0, 1)["singlet_estimate"] == "1"
    assert flight.signs(rows, "panel", 0, 2)["singlet_estimate"] == "0"
    rows[2]["panel_X"] = "?"*13
    with pytest.raises(ValueError):
        flight.signs(rows, "panel", 0, 2)
    for d in (2, 5):
        p = sp.Rational(d+1, 2*d)
        assert sp.simplify(flight.flight_limit(p, d) - p) == 0
        assert flight.flight_limit(1, d) == sp.Rational(1, d**2)


def test_source_route_starts_at_formation(monkeypatch):
    # The vacancy contact precedes the birth. Only the two later
    # exchanges transport the stock from that birth to the distant reader.
    services = [(1, 0, 4, 0, 1), (2, 0, 1, 0, 2),
                (3, 0, 2, 1, 1), (4, 2, 3, 1, 1)]
    monkeypatch.setattr(flight, "open_contacts", lambda rows: ({}, services, {(0, 1): [1, 0]}))
    cases, _ = flight.select(range(5))
    assert cases == [(0, 1, 3, [[3, 0, 2], [4, 2, 3]], [])]
    services[0] = (1, 0, 4, 1, 1)
    with pytest.raises(ValueError, match="sharp load"):
        flight.select(range(5))
