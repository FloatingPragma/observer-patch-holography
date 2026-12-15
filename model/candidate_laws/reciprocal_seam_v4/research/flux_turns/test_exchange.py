"""Compare the ordered-load receiver with literal transport of both spin inputs."""

import json
from functools import partial
from itertools import permutations
from unittest.mock import patch

import numpy as np
import pytest

from ... import runner
from ...dynamics import RATE, WORK_PER_PHASE, Sector
from ..charged_words.words import group
from . import junction, occupation, prediction, turns


def test_collar_and_path_controls():
    r = junction.replay(turns.sparse())
    assert r["collars"] == 16
    a = r["parallel"]
    assert a["squares"] == [9, 18, 27, 18, 9, 0]
    assert a["cross"][-1] == a["undo"][-1] == (0, 0, 0)
    assert a["cross"] != a["undo"]
    for name, result in zip(("parallel", "copied", "orthogonal", "even"),
                            (1, .5, .5, 0), strict=True):
        assert r[name]["difference"] == pytest.approx(result, abs=1e-12)


def test_address_permutations_predict_every_scheduled_count():
    s = junction.source()
    base = Sector(s.edges, junction.START, (0,)*3)
    r = [junction.propagate(12, setting, s.ports)
         for setting in ("parallel", "even", "orthogonal")]
    for j, t in enumerate((s, base)):
        p = np.array([abs(t.evolve(n))**2 for n in range(1, 13)])
        np.testing.assert_allclose(r[j], p, atol=1e-12, rtol=0)
    np.testing.assert_allclose(r[2], (r[0]+r[1])/2, atol=1e-12, rtol=0)
    idle = (group().unit,)*3
    for setting, expected in (("parallel", r[1]), ("orthogonal", r[2])):
        np.testing.assert_allclose(junction.propagate(12, setting, idle),
                                   expected, atol=1e-12, rtol=0)
    assert r[0][-1, s.words.index((5, 5, 0, 0))] == pytest.approx(.616823898)
    assert occupation.ordered(junction.source(odd=False).weights, s) is None


def test_all_slot_choices_and_all_small_trees():
    rows = occupation.census()
    assert sum(r["count"] for r in rows) == 64
    assert {r["active"]: r["count"] for r in rows if r["minus"]} == {2: 18, 3: 6}
    assert occupation.trees(8) == dict(limit=8, trees=27, releases=408,
                                       inputs=7896, steps=51944)


def test_disjoint_operations_and_local_reversal():
    w = group()
    for ports in permutations(turns.sparse()):
        s = turns.Release(prediction.EDGES, prediction.LOAD, [-1, 3, 0, 2, -3],
                          ports=ports)
        assert occupation.ordered(s.weights, s) is not None
        for k, (a, b) in enumerate(s.edges):
            t = s.exchange(k)
            np.testing.assert_array_equal(t, t.T)
            np.testing.assert_array_equal(t @ t, np.eye(len(t)))
            for l, edge in enumerate(s.edges):
                if not set(edge) & {a, b}:
                    u = s.exchange(l)
                    np.testing.assert_array_equal(t @ u, u @ t)
            for i, row in enumerate(s.fluxes):
                delta = s.fluxes[s.swaps[k, i]][k]-row[k]
                f, p, j = turns.star(s, a, k, row, ports)
                # Compare the first end on its own with literal address moves.
                after = list(f)
                after[j] += delta
                np.testing.assert_array_equal(junction.translation(j, f, after, p),
                                              w.table[turns.difference(f, p, j, delta)])


def test_signed_work_every_matching():
    s = turns.Release(prediction.EDGES, prediction.LOAD, [0]*5)
    v = s.evolve(8)
    for layer in s.layers:
        total = s.work(v, layer)["total"]/WORK_PER_PHASE
        y = s._generator(layer)
        assert total == pytest.approx(np.vdot(v, y @ v).real)
        assert np.min(np.linalg.eigvalsh(y)) > -1e-12
        for k in layer:
            assert np.max(abs(y-s._generator(tuple(j for j in layer if k != j))
                              -RATE*(np.eye(len(v))-s.exchange(k)))) < 1e-12


def test_one_charge_predicts_two_junctions():
    r = prediction.run()
    assert r["residual"] < 1e-12
    assert min(r["contrast"]) > .09
    assert np.max(abs(np.array(r["hits"])/r["trials"]-r["prediction"])) < r["error"]
    assert max(r["contrast"]) > .44
    assert r["rates"][1][0] == pytest.approx(.06796241)
    assert r["control"][1][0] == pytest.approx(.00170718)
    with pytest.raises(ValueError):
        prediction.infer(np.full((3, 4), .5), r["error"])
    with pytest.raises(ValueError):
        junction.source(ports=(group().unit,)*2)


def test_sparse_rule_preserves_reference_but_the_three_axis_rule_changes_birth():
    reference = json.loads(runner.FILE.read_bytes())
    with patch.object(runner, "Sector", partial(turns.Release, ports=turns.sparse())):
        runner.check(runner.run(), reference)
    with patch.object(runner, "Sector", partial(turns.Release, ports=turns.axes())):
        other = runner.run()
    assert other["birth"]["banks"][1]["probabilities"][0] == pytest.approx(.4734901937)
    assert reference["birth"]["banks"][1]["probabilities"][0] == pytest.approx(.5265098063)
