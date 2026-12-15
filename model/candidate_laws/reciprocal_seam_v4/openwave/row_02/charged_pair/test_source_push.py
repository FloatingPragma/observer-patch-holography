"""Compare the finite stops with an interior rotation and challenge the reader."""

from copy import deepcopy
import json
from math import cos, hypot, pi, sin
from pathlib import Path

import numpy as np
import pytest

from ....runner import check
from . import source_push as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def contains(interval, x):
    assert interval[0] <= x <= interval[1]


def bulk(g, d, k, v):
    """Two rotations suffice for the predecessors of the central crossing."""
    w = hypot(g, d)
    s = 1j*g*sin(w)/w
    c = cos(w)+1j*d*sin(w)/w
    a = np.array([[c, s], [s, c.conjugate()]])
    b = np.array([[c, s*np.exp(-1j*k)], [s*np.exp(1j*k), c.conjugate()]])
    out = []
    for _ in range(2):
        before = a @ v
        v = b @ before
        out.append(abs(v[0])**2-abs(before[0])**2)
    return np.array(out)


def test_native_stops_and_polarization():
    check(m.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    for row in [*DATA["panels"], DATA["high"], DATA["reduced"]]:
        d = (2*row["field"]+3)/72
        g = pi/5 if row is DATA["reduced"] else pi/4
        w = hypot(g, d)
        angle = 2/3 + (.06 if row is DATA["high"] else 0)
        obs = row["measured"]
        contains(obs["push"], angle)
        contains(obs["gain"], g)
        contains(obs["tilt"], d/g)
        contains(obs["lower_shift"], w-g)
        contains(obs["half_trace"], cos(2*w))
        assert abs(cos(w)*cos(2*w))**24 < 1e-14
        assert row["blank_signs"] == [1, .5]
        for rate, value in zip(row["push_signs"], (cos(angle), sin(angle)), strict=True):
            assert abs(2*rate-1-value) < 2e-11
        inertia = sin(2*w)*(w/(g*sin(w)))**2
        contains(obs["inertia"], inertia)
        assert np.ptp(obs["inertia"]) < 1.4e-6
        if row is not DATA["high"]:
            contains(obs["implied_field"], row["field"])
        # Supply the exact rest vector only to this independent check.
        v = np.sqrt([(1+d/w)/2, (1-d/w)/2])
        trials = [(0, row["blank"])]
        for n, pair in enumerate(row["readings"], 1):
            trials.extend([(n, pair[0]), (-n, pair[1])])
        for n, bank in trials:
            expected = bulk(g, d, n*angle, v)
            for i, weight in enumerate((d/w, g/w)):
                measured = 4*np.diff([.5, *bank[i::2]])
                assert max(abs(measured-weight*expected)) < 5e-11
            for reading, value in zip(m.current(bank, d/g), expected, strict=True):
                contains(m.bounds(reading), value)


def test_price_against_localized_sign_measurements():
    clock = json.loads(Path(m.__file__).with_name("single_end.json").read_bytes())
    for row in DATA["panels"]:
        local, = [p for p in clock["panels"] if p["field"] == row["field"]]
        assert row["strict"] == local["strict"]
        for endpoint in local["ends"]["receiver"]["mean"]:
            contains(row["measured"]["lower_shift"], endpoint)


def test_backreaction_and_changed_laws():
    normal = DATA["panels"][0]
    high, reduced = DATA["high"], DATA["reduced"]
    assert normal["blank"] == high["blank"]
    assert high["measured"]["implied_field"][1] < -1.04
    assert high["measured"]["inertia"][1] < 2.001
    assert reduced["push_signs"] == normal["push_signs"]
    assert reduced["measured"]["inertia"][0] > 2.75
    # The squared field has cross price 18/108 per shared link per wait.
    for f in (-1, -2, 0, -3):
        q = m.action(f)-m.action(f, False)
        assert np.max(abs(q-q[0]-np.repeat(np.arange(4), 2)*2/3)) < 1e-12


def test_reject_incomplete_or_inconsistent_records():
    r = DATA["panels"][0]
    with pytest.raises(ValueError, match="blank"):
        m.estimate([.51]*4, r["readings"])
    with pytest.raises(ValueError, match="push"):
        m.estimate(r["blank"], [[r["blank"]]*2]*4)
    bad = deepcopy(r["readings"])
    bad[3][0][-1] += .0001
    with pytest.raises(ValueError, match="held-out"):
        m.estimate(r["blank"], bad)
    with pytest.raises(ValueError, match="check required"):
        m.estimate(r["blank"], r["readings"][:3])
