"""Check native tags and test clock controls without refitting the states."""

import json
from fractions import Fraction as Q
from math import atan, cos, pi, sin, sqrt, tan
from copy import deepcopy

import numpy as np
import pytest

from . import read
from . import records as r


def stored():
    return json.loads((r.HERE / "record.json").read_bytes())


def test_replay_and_shorter_path_control():
    assert read.measure() == stored()
    w = json.loads(r.FILE.read_bytes())
    late = deepcopy(w)
    row = next(x for x in late["entries"] if x[0] == r.FAR)
    row[1] -= 1
    with pytest.raises(AssertionError):
        r.native(late)


def test_verified_origin_order():
    record = stored()
    assert [p["commits"] for p in record["stops"]] == [2, 3, 2, 3]
    for s in record["stops"]:
        commits = record["journals"][str(s["owner"])]["commits"]
        assert [
            i
            for i, entries in enumerate(commits, 1)
            if s["tag"] in [e[0] for e in entries]
        ] == [s["commits"]]
    # Source and its partner are each beyond three commits for Far.
    far = record["journals"][str(r.FAR)]["commits"]
    assert all(x[0] not in (r.SOURCE, r.OTHER) for updates in far for x in updates)
    # Relabeling the passive stop changes the correspondence.
    missing = deepcopy(record)
    missing["journals"][str(r.FAR)]["commits"][2] = [
        x for x in far[2] if x[0] != r.NEAR
    ]
    with pytest.raises(AssertionError):
        read.stops(missing)


def test_phase_and_omission():
    path = stored()["path"]
    for z in (0, 1 / 3):
        g = (
            read.inc.rec.START
            if z == 0
            else read.inc.step(read.inc.rec.START, "O", "B")[0] / sqrt(0.75)
        )
        for d, h in [(read.ball.D, read.ball.H), (pi / 6, pi / 3), (pi / 2, pi / 3)]:
            p = [z * cos(d) + t * sqrt(1 - z * z) * sin(d) for t in (1, -1)]
            c = [cos(h / 2) ** 2 + 1j * sin(h) * v / 2 for v in p]
            phases = [atan(tan(h / 2) * u) for u in p]
            angles, marks = read.turns(g, path, d, h)
            for k in (r.NEAR, r.FAR):
                n = path.index(k) - path.index(r.OTHER)
                assert read.decode(marks[k], c) == [n]
                np.testing.assert_allclose(
                    [x**n for x in c], marks[k], rtol=0, atol=1e-13
                )
            alt, changed = read.turns(g, path, d, h, skip=path[-2])
            assert read.decode(changed[r.NEAR], c) == [2]
            assert read.decode(changed[r.FAR], c) == [4]
            np.testing.assert_allclose(
                np.array(angles)[:, 0], [phases[0] - phases[1]] * 2, atol=1e-12, rtol=0
            )
            assert abs(alt[1][0] / angles[1][0] - 2 / 3) < 1e-12


def test_separating_resolutions():
    for case, panel in zip((False, True), stored()["hand"][1:], strict=True):
        lower, upper = read.interval(case)
        s = Q(8, 9)
        # Each quadrature error <=1e-4. Each phase error <1e-3.
        assert sqrt(2) * 1e-4 / (3 / 4) ** 5 < sin(0.001)
        a, b = panel["O_phase_per_commit"], panel["B_phase_per_commit"]
        err = 0.002
        if case:
            assert lower > s and ((b - err) / (a + err)) ** 2 > float(s)
        else:
            assert upper < s and ((b + err) / (a - err)) ** 2 < float(s)
