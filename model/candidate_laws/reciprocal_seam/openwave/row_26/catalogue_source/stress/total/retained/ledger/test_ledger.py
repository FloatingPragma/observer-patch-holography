from fractions import Fraction as Q
import json

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger import (
    read as m,
)


def test_enclosure():
    result = m.run()
    assert result == json.loads((m.HERE / "readings.json").read_text())
    assert result["cut"]["tour_lengths"] == [18, 12, 10]
    owners = set(result["cut"]["owners"])
    assert len(owners) == 15
    assert set(result["cut"]["outward_bridge"]) & owners == {1360241592}
    assert all(
        sum(map(Q, z["credits"])) == Q(25, 1224) for z in result["reciprocal"]["routes"]
    )
    assert (
        result["launch_work"]["service_minus_reference_positive_slope"] == "2575/249696"
    )
    assert result["launch_work"]["weighted_reference_positive_slope"] == "-25/249696"
    assert [z["bridge_stock_changes"] for z in result["launch_work"]["tours"]] == [
        0,
        2,
        0,
    ]


def test_wrong_cut():
    g, d = m.held.gradients()
    db = json.loads((m.r.price.HERE / "sample.json").read_bytes())[1]
    with pytest.raises(AssertionError):
        m.enclosure(db, g, d, [dict(exchanges=[[1360241592, 1360241544]])])
    # Dropping the one zero-price internal contact hides a stock address.
    with pytest.raises(AssertionError):
        m.enclosure(db, {e: x for e, x in g.items() if d[e]}, d, [])


def test_first_step():
    # Independent expansion of all three ticket pulses. Blank broadening
    # adds only a common multiple of the zero first-moment slope.
    control = m.control(*m.held.gradients())

    def moment(power, service, a, b, c):
        def arm(v):
            return (
                Q(1, 2) * ((v + service) ** power + v**power)
                - (
                    5 * (v + a) ** power
                    + 29 * (v + b) ** power
                    + 30 * (v + c) ** power
                    + 344 * v**power
                )
                / 408
            )

        return arm(-Q(281, 204)) - arm(-Q(331, 204))

    def raw(n):
        return moment(n, 3, 0, 3, 3), moment(n, Q(7, 3), Q(1, 3), Q(2, 3), Q(2, 3))

    assert control["incident_pairs"] == 32
    assert Q(control["absolute_current_before_cancellation"]) > 0
    assert raw(1) == (0, 0)
    assert raw(2) == (36 * Q(3625, 249696),) * 2
    before, after = raw(3)
    assert after - before == Q(control["cube_slope_change"]) == -Q(24875, 62424)
