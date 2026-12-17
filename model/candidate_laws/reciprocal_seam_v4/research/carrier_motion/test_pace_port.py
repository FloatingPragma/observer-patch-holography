import json
from itertools import product

import numpy as np

from . import dial_space as survey
from . import pace_port as p
from .test_motion import same, saved


def test_replay_and_independent_bases():
    out = saved("pace_port")
    for bases in (False, True):
        report = json.loads(json.dumps(p.make(private=bases)))
        same(report, out)
    assert out["shortest_vertex_word"] == [4, 4, 11]
    assert out["calibration"]["equal"]["all_links"] == [1] * 10
    assert out["allowance"] * 30 < 0.020


def test_against_held_field_and_moving_survey():
    report = saved("pace_port")
    x = np.array(report["squares"])
    np.testing.assert_allclose(
        x[:7, :7], saved("dial_port")["panels"][0]["squared_ranges"], rtol=0, atol=1e-10
    )
    panel = saved("dial_space")
    for records in panel["panels"]:
        for i, j in survey.QT:
            lo, hi = records["range_intervals"][p.NAMES[i] + p.NAMES[j]]
            assert lo <= x[i, j] <= hi
    assert report["raw_source_differences"] == ["1Z", "2Z", "YZ", "WZ"]
    assert report["raw_closure_error_squared"] > 1
    assert abs(report["raw_tree_YZ"] - (3 - 2 / np.sqrt(5))) < 1e-10


def test_handedness_and_circle_controls():
    report = saved("pace_port")
    _, _, ports = p.wiring()
    rays, _ = p.mouth_rays(ports)
    for bank, obs in zip((rays[:10], rays[10:]), report["handedness"], strict=True):
        x, y, z = (bank[:, 0] - bank[:, 1])[list(p.FIRST)]
        bracket = (0.5j * np.trace(z @ (y @ x - x @ y))).real
        assert abs(obs["derivative"] - bracket) < 1e-11
        assert bracket < -0.47
        assert p.chirality(bank[:, ::-1])["derivative"] > 0.47
    loop = report["loop"]
    assert min(loop["returned"]) == 1
    assert loop["extra_vertex_34"][0] == 1
    assert max(loop["extra_vertex_34"][1:]) < 0.524
    baseline = p.exchange(p.path(6, p.HUB))
    assert np.linalg.norm(np.array(report["loop_flux_from_X"]) - baseline) ** 2 > 5.99


def test_why_closure_alone_is_insufficient():
    a = np.array(saved("pace_port")["oriented_mouth_table"])
    alternatives = set()
    closed = set()
    for b in product((0, 1), repeat=10):
        gram, _, gap = p.metric(a, b)
        key = tuple(gram.ravel())
        alternatives.add(key)
        if gap < 1e-10:
            closed.add(key)
    # One branch has no closing circuit. A common response comparison
    # on the other contacts is necessary to extend the orientation.
    assert len(alternatives) == 4
    assert len(closed) == 2


def test_exact_word_over_booked_cyclotomic_field():
    exact = p.charts.exact
    proj, opp = exact.turns()
    currents = [exact.direct_sum(c, -w) for c, w in proj]
    turns = [
        exact.pulse(proj[opp[i]], -12) * exact.pulse(proj[i], 12) for i in (4, 4, 11)
    ]
    u = turns[2] * turns[1] * turns[0]
    _, _, slots = p.wiring()
    for a, b in p.EDGES:
        i, j = (a, b) if a in p.A else (b, a)
        assert u * currents[slots[i, j]] == currents[slots[j, i]] * u
        assert u * currents[opp[slots[i, j]]] == currents[opp[slots[j, i]]] * u
