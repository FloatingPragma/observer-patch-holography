"""Cross-check the current interferometer without preparing angular signs."""

from math import sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_moment as m


def test_projected_charges_from_all_words():
    v, rate, (x, y, z, t), skip = m.operators()
    assert abs(rate-m.source.fringe(0, "prepared")[0]) < 1e-14
    assert np.linalg.norm(v[4:]) < 1e-12
    np.testing.assert_allclose(m.rows()@m.rows().T, [
        [1, 0, 1/sqrt(5), 0], [0, 1, 2/sqrt(5), 0],
        [1/sqrt(5), 2/sqrt(5), 1, 0], [0, 0, 0, 1]], atol=2e-14)
    for r, op in [(1, x), (1, y), (1, z), (-1, t)]:
        g = (10+7*r*sqrt(2)-2*r*sqrt(5)+7*sqrt(10))/60
        target = np.repeat([5, 10, 11, 25, 26], 4)*g/(44*sqrt(60))
        np.testing.assert_allclose(op+op.T, 0, atol=2e-14)
        np.testing.assert_allclose(np.linalg.svd(op, compute_uv=False)[::-1], target, atol=2e-14)
    np.testing.assert_allclose(x@y+y@x, 0, atol=2e-15)
    np.testing.assert_allclose(x@t-t@x, 0, atol=2e-15)
    np.testing.assert_allclose(z, (x+2*y)/sqrt(5), atol=2e-14)
    np.testing.assert_allclose(x@x, y@y, atol=2e-15)
    assert np.linalg.norm((skip+skip.T)@v) > .007
    assert np.linalg.norm((skip-skip.T)@v) > .001


def test_both_weak_outcomes_and_gain():
    v = m.operators()[0]
    target = dict(perpendicular=0, parallel=1, oblique=.2, two_charts=1, order_copy=.5,
                  no_middle=.9502734833913, half_gain=0)
    data = m.run()["data"]
    for name, a, b, copy in m.settings():
        item = data[name]
        assert sum(item["counts"]) == item["prepared"] < m.TRIALS
        if name == "parked":
            assert not item["success"] and not item["accepted"] and "bright" not in item
            continue
        p = m.fringe(a, b, v, copy)
        assert abs(p[0].sum()/p.sum()-target[name]) < 1e-12
        assert abs(item["bright"]-target[name]) < item["radius"] < .011
        assert min(np.array(item["counts"][:4]).reshape(2, 2).sum(axis=0)) > 10000
        if name != "no_middle":
            assert abs(p[:, 1].sum()/p.sum()-.37985681786049) < 1e-12
    assert abs(data["half_gain"]["success"]*4-data["parallel"]["success"]) < 1e-16


def test_equal_length_turns_for_every_input():
    # Compare three 120-degree rotations with three identity pairs.
    x, y = m.operators()[2][:2]
    sixty = (x+sqrt(3)*y)/2
    u, hold = sixty@x, x@x
    for steps, phase in [(3, -1), (6, 1)]:
        turn = np.linalg.matrix_power(u, steps)
        wait = np.linalg.matrix_power(hold, steps)
        assert np.linalg.norm(turn-phase*wait) < 1e-11*np.linalg.norm(wait)
    a = u.T@u
    np.testing.assert_allclose(a, hold.T@hold, atol=1e-17)
    assert np.linalg.eigvalsh(a)[0] > 1e-9
