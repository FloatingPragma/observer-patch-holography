import json
from itertools import combinations
from pathlib import Path

import numpy as np

from ....reciprocal_seam.electric import CHARGE_THIRDS, repair_terms
from . import neutral_control as nc

RECEIPT = json.loads(Path(nc.__file__).with_suffix(".json").read_text())


def test_receipt():
    assert RECEIPT["catalogue_sha256"] == nc.PINS
    c = RECEIPT["counts"]
    assert RECEIPT["patterns"] == 15979
    assert [x["groups"] for x in c.values()] == [139530, 134809, 23, 4691, 7]
    for key, value in c["all"].items():
        assert value == sum(v[key] for k, v in c.items() if k != "all")
    for b in c.values():
        assert b["neutral_slots"] == sum(b[f"slots_distance_{d}"] for d in (1, 2, 3))
        assert b["direct_groups"] <= b["direct_bridges"] <= b["bridges"]
    assert c["closed_tree"]["direct_groups"] == 64506
    assert c["closed_tree"]["direct_bridges"] == 72936
    assert c["closed_tree"]["neutral_slots"] == 426536
    for load in [(0, 6), (6, 0)]:
        assert {(x.left, x.right) for x in repair_terms(*load)} == {(4, 5), (5, 4)}
    assert CHARGE_THIRDS[0] == CHARGE_THIRDS[4] == 0 and CHARGE_THIRDS[5] == -3
    t = {
        "repairs": 3,
        "cycles": 0,
        "bridges": 2,
        "strict": list(map(list, nc.EDGES[:3])),
        "quiet": list(map(list, nc.EDGES[3:])),
    }
    b = nc.classify(t, "CBCCBB")
    assert b["slots_distance_1"] == 2 and b["slots_distance_3"] == 1


def test_every_charge_layout_embeds_with_same_fields_and_swaps():
    g = nc.guide(())
    assert g.exterior == (0, -3, 0, 0, -3, -3)
    assert g.layers == ((0, 1, 2), (3, 4))
    for n in (1, 2, 3):
        s = nc.guide(nc.NEUTRAL[:n])
        assert g.exterior == s.exterior
        orig = [g.words.index(tuple(x or 4 for x in w)) for w in s.words]
        embed = np.eye(len(g.words))[orig]
        assert np.all(embed.sum(axis=0) == (1 if n == 3 else 3))
        np.testing.assert_array_equal(np.array(g.fluxes)[orig], s.fluxes)
        for p, q in zip(g.swaps, s.swaps, strict=True):
            np.testing.assert_array_equal(embed[:, p], embed[q])


def test_bridges_reconstruct_neutral_agreement_on_fresh_inputs():
    # One bridge needs no booking. The other needs two full swaps.
    for n in range(4):
        for holes in combinations(nc.NEUTRAL, n):
            s = nc.guide(holes)
            v = s.launch()
            rates = []
            for e, x, y, bookings in ((3, 1, 4, (0, 1)), (4, 4, 5, ())):
                w = v
                for k in bookings:
                    w = w[s.swaps[k]]
                rate = (1 - s.work(w, (e,))["swap_means"][0]) / 2
                assert rate == 0.5 * ((x in holes) != (y in holes))
                rates.append(rate)
            assert (sum(rates) > 0) == (0 < n < 3)


def test_terminal_prediction_and_known_vacancy():
    r = nc.trials()
    for name, values in r.items():
        for k, x in values.items():
            assert abs(x - RECEIPT["fresh"][name][k]) < 2e-11
    for name in ("all", "symmetric_one"):
        for key, expected in r["intact"].items():
            assert abs(expected - r[name][key]) < 2e-11
    assert r["sharp_4"]["lower_4_at_3"] - r["intact"]["lower_4_at_3"] > 0.029
    assert r["sharp_4"]["field_24_at_3"] - r["intact"]["field_24_at_3"] > 0.087
    for tag in (4, 0):
        s = nc.Sector([(0, 1)], {0: tag, 1: 0}, (5,))
        assert s.work(s.launch(), (0,))["swap_means"] == [int(tag == 0)]
        for count, prob in enumerate((0, 0.5, 1)):
            assert abs(s.distribution(count).get((0, 4), 0) - prob * (tag == 4)) < 1e-12
