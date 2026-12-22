"""Challenge the delayed arrivals using propagation of every competing gain."""

import json
from math import atan, pi

import numpy as np
import pytest

from . import further


def test_receipts():
    data = further.report()
    assert data == json.loads(further.OUT.read_bytes())
    assert len(data["trials"]) == 157
    assert [p["e"] for p in data["trials"] if not p["prepared"]] == [68, 64]
    summary = data["summary"]
    assert [
        (v[0]["total"], v[0]["isolated"], v[0]["on_target"]) for v in summary.values()
    ] == [(6048, 6048, 6022), (336, 150, 150), (210, 120, 120)]
    assert [v["on_target"] for v in summary["aperture"]] == [6022, 6048, 4619]


def test_two_windows_and_thresholds():
    trials = json.loads(further.OUT.read_bytes())["trials"]
    select = {(r["e"], r["w"], r["sign"]): r for r in trials if r["seed"] == 202612905}
    u, b, c = 2 * pi / 5, 3 * pi / 5, pi - atan(2) / 2

    def check(e, w, sgn, v, angle, t, coarse=None, other=None):
        trial = select[e, w, sgn]
        r = trial["rows"][v]
        assert trial["prepared"] and r["v"] == v and r["raw"] == t
        assert r["angle"] == pytest.approx(angle, abs=1e-14, rel=0)
        assert r["first"] == [t, t, t if coarse is None else coarse]
        assert all(r["isolated"]) and r["other_from"] == other

    for sign in (-1, 1):
        check(43, 0, sign, 12, u, 2)
        check(43, 0, sign, 11, c, 5, 7)
        check(10, 0, sign, 12, c, 5, 7)
        check(20, 0, sign, 27, u, 2)
        check(20, 0, sign, 18, c, 5)
    check(75, 2, 0, 16, u, 4, other=5)
    check(75, 2, 0, 2, c, 7, other=8)
    check(68, 3, 0, 23, b, 6, other=7)
    check(68, 3, 0, 25, b, 6, other=8)
    assert not any(select[68, 3, 0]["rows"][12]["isolated"])


def test_all_competing_inputs():
    # Grow sets forward from other changed transfers, independently of
    # the all-pairs shortest-path matrix used for the backwards test.
    for _, _, base, trial, e, sign, w, m in further.cases():
        _, _, diff, _ = further.read.match(base, trial, e, sign, w)
        arrival = further.competitors(m, diff, e, w)
        blocked = np.zeros(len(arrival), bool)
        if w == 1:
            blocked[m["edges"][e]] = True
        for t, gains in enumerate(diff):
            np.testing.assert_array_equal(blocked, arrival <= t)
            spill = blocked[m["edges"]].any(axis=1)
            changed = gains.copy()
            if t == w - 1:
                changed[e] = False
            blocked[m["edges"][spill | changed]] = True


def test_absence_can_survive_later_contamination():
    # A second gain at write seven on a seam of vertex 2 must disqualify
    # a first hit on t=7, while leaving silence through t=6 untouched.
    for _, seed, base, trial, e, sign, w, m in further.cases():
        if (seed, e, w) != (202612905, 75, 2):
            continue
        _, _, diff, _ = further.read.match(base, trial, e, sign, w)
        assert further.isolated(m, diff, e, w, 2, 7)
        diff[6, np.flatnonzero((m["edges"] == 2).any(axis=1))[0]] = True
        assert further.isolated(m, diff, e, w, 2, 6)
        assert not further.isolated(m, diff, e, w, 2, 7)
        with pytest.raises(ValueError, match="censored"):
            further.isolated(m, diff, e, w, 2, len(diff))
        return
    pytest.fail("missing second launch")
