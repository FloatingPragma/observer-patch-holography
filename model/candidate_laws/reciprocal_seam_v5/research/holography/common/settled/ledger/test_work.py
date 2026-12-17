"""Check spatial continuity, the branch control, cut residuals and pulse offsets."""

import json
from math import log, pi

import numpy as np
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.ledger import (
    work as w,
)

e = w.e


def receipt():
    return json.loads((w.HERE / "readings.json").read_text())


def test_replay():
    assert w.render() == (w.HERE / "readings.json").read_text()


def test_local_flux_on_every_transition():
    fields = e.archive()["fields_right"]
    stay, swap, hops, _, levels, _ = e.process(fields)
    for h in range(e.N):
        i, q = e.STATES[h % e.WIDTH]
        assert e.STATES[stay[h] % e.WIDTH] == (i, q)
        if not hops[h]:
            continue
        j = int(levels[h])
        k, q2 = e.STATES[swap[h] % e.WIDTH]
        current = (i == j) - (i == j + 1)
        for u in e.ALL:
            assert (k == u) - (i == u) == current * ((u == j + 1) - (u == j))
        E = fields[j] + sum(r <= j for r in q) - sum(r <= j for r in e.PLUS)
        new = E + (j in q2) - (j in q)
        p = e.rate(abs(new * new - E * E))[0]
        assert p == hops[h]
        if j == 9:
            assert E == 4 + int(10 not in q)
            assert new * new - E * E == 9 * (int(10 not in q2) - int(10 not in q))


def test_measured_activated_cost_and_replacement():
    for other in [0, 1, 2]:
        for field in [-2, 0, 4]:
            z = []
            for own in [4, 0]:
                t = w.law.Sector([(0, 1)], {0: own, 1: other}, [field])
                z.append(t.work(t.launch(), [0])["exchange"] / 6)
            assert z[0] == pi / 4
            assert z[0] - z[1] == pi / 4 * int(other == 0)


def test_transfer_alternatives():
    results = receipt()["cut_2_10_by_last_field"]
    a, b = results["4"], results["-5"]
    assert a["activation_slope_over_g"] == b["activation_slope_over_g"]
    assert a["slope_at_one_bit_per_mark"] > 0.00035
    assert a["flat_weighted_slope_rad"] > 0 > b["flat_weighted_slope_rad"]
    assert a["vacancy_excess_slope_over_g"] * log(2) < 0.00018
    assert abs(results["0"]["flat_weighted_slope_rad"]) < 1e-8
    assert results["-1"]["flat_weighted_slope_rad"] < -0.002


def test_launch_on_held_centres():
    a = receipt()
    launch = np.array(a["opening"]["slopes"])
    for left, right in [(2, 8), (3, 9), (4, 10), (2, 10)]:

        def W(i, left=left, right=right):
            return (i - left) * (right - i) / (right - left)

        mid = np.array([W(i) for i in range(3, 10)])
        site = (W(6.5) + W(7.5) - W(4.5) - W(5.5)) / 2
        assert abs(launch[0] @ mid - site) < 1e-10
        assert abs(launch[2] @ mid) < 1e-10
        if left + right == 12:
            assert np.max(abs(launch @ mid)) < 1e-10
