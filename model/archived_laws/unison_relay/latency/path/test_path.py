"""Independent checks on delivered words and sensitivity of the timing hypotheses."""

from collections import Counter
from itertools import pairwise
from math import ceil
from pathlib import Path
import json

import numpy as np
import pytest

from ....unison_reply import front, packet
from ...echo.test_echo import compare
from . import bounds, circuit, read, runs

HERE = Path(__file__).parent


def saved(name):
    return json.loads((HERE / (name + ".json")).read_bytes())


def test_inventory():
    result = circuit.report()
    compare(result, saved("circuit"))
    panel = Counter()
    for row in result["panels"].values():
        panel.update(row["counts"])
    assert panel == dict(
        total=384,
        writes=1430,
        zero=43,
        one=80,
        unique_intervals=942,
        moves=828,
        return_before_close=1,
    )
    assert len(result["round_trips"]) == 71
    assert result["within"]["hand"]["first_read"] == dict(write=41, home=3, sign=1)
    assert all(
        x["first_read"] == dict(write=13, home=11, sign=-1) for x in result["close"]
    )


def test_follow_each_contact():
    # Check all reported transfers with a full local-load ledger in a legal order.
    for name, (i, t, h) in runs.load():
        w = front._words(i)
        state = w[37, :, -1] // 3 % 3
        assert np.flatnonzero(state == 2).tolist() == [17]
        logs = []
        peer = t["lab"][38]
        for a, b in front._contacts(peer):
            first, second = peer[a].tolist().index(b), peer[b].tolist().index(a)
            old, new = state[a], state[b]
            x, y = w[38, a, first], w[38, b, second]
            assert (x // 27, y // 27) == (old, new)
            if old != new and max(old, new) == 2:
                if x // 3 % 3 != old:
                    logs.append((a, b) if old == 2 else (b, a))
            state[a], state[b] = x // 3 % 3, y // 3 % 3
        assert logs == list(pairwise(saved("read")["cases"][name]["route"]))
        assert np.flatnonzero(state == 2).tolist() == [7 if name == "A" else 19]
        if name == "A":
            bad = w[38].copy()
            bad[13, 0] = 50
            with pytest.raises(ValueError, match="contact"):
                circuit.walk(bad, peer, 17, 2)


def test_intervention():
    results = read.read()
    compare(results, saved("read"))
    a, b = results["cases"].values()
    assert (a["writes"], b["writes"]) == (41, 40)
    assert a["witnesses"]["17"]["words"] == [68, 52, 68]
    assert b["witnesses"]["17"]["words"] == [68, 40, 40]
    assert (a["local"], b["local"]) == (1, 0)
    assert results["shift_at_12"] == pytest.approx(1)
    assert 24 in results["changed_closes"]
    with pytest.raises(ValueError):
        read.local([68, 52])


def test_angle_control():
    report = saved("circuit")
    measured = np.array(json.loads(circuit.patch.CHART.read_bytes())["gram"])
    eig, basis = np.linalg.eigh(measured)
    coords = basis[:, -3:] * np.sqrt(eig[-3:])
    raw = coords[report["angles"]["points"]].sum(axis=1)
    points = raw / np.linalg.norm(raw, axis=1, keepdims=True)
    angles = np.degrees(np.arccos((points[:-1] * points[1:]).sum(axis=1)))
    np.testing.assert_allclose(angles, 36, atol=1e-10, rtol=0)
    assert (3 * (angles - 4) > report["angles"]["difference"][1] + 4).all()
    assert [ceil(a / 70) for a in (36, 60, 72, 108, 120, 144, 180)] == [
        1,
        1,
        2,
        2,
        2,
        3,
        3,
    ]
    assert report["angles"]["corner"][1] + 5 < 70
    assert report["angles"]["centres"][0] - 20 > report["angles"]["difference"][1] + 4
    # Count two-write returns at different centre angles from the archived faces.
    with np.load(runs.DATA, allow_pickle=False) as z:
        info = packet.unpack(z, "A")[0]
    raw = coords[info["faces"]].sum(axis=1)
    centres = raw / np.linalg.norm(raw, axis=1, keepdims=True)
    far = [
        (key, k)
        for key, k, q, a, b in report["round_trips"]
        if np.dot(centres[a], centres[b]) < 0
    ]
    assert far == [(202612280, 8)]


def test_bounds():
    report = bounds.report()
    assert report == saved("bounds")
    assert report["visible"] == 600
    assert report["lags"] == [[2, 3], [3, 1]]
    assert report["limits"]["interior"]["elapsed"] == 76
    assert report["limits"]["interior"]["denominator"] == 80


def test_limits_are_only_closure():
    _, bins = bounds.panel()
    controls = saved("controls")
    for key in ("lower", "upper"):
        with pytest.raises(ValueError):
            bounds.verify(bins, controls[key], True)
    modified = controls["interior"]
    modified["delays"][12] += 80
    with pytest.raises(ValueError, match="visibility"):
        bounds.verify(bins, modified, True)
