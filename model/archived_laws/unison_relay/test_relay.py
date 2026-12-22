"""Check the concrete arms, an independent conditional reader and the controls."""

import json
from math import log

import numpy as np
import pytest

from ..common import run_unison
from ..unison_reply import front, packet
from ..unison_reply.cut_clock import clock
from . import acquire, fresh, law, return_path, score, trace


def saved(name):
    return json.loads((acquire.HERE / (name + ".json")).read_bytes())


def verify_signs(arm, p, draws):
    i, _, h = arm
    w = front._words(i)
    mask = (w // 27 != w // 3 % 3).any(axis=2) & (w[:, :, -1] // 3 % 3 == 1)
    np.testing.assert_array_equal(h != 0, mask)
    np.testing.assert_array_equal(h[mask] > 0, draws < p[mask])


def test_capture():
    result = score.report()
    assert result == saved("score")
    assert result["reply"]["sign_matches"] == 64
    assert result["relay"]["sign_matches"] == 17
    for name in ("reply", "relay"):
        assert result[name]["max_contrast_error"] < 1e-9
    assert result["relay"]["polarity"]["tail"] < 0.01
    assert result["relay"]["direction"]["tail"] > 0.01
    assert min(result["relay"]["llr"].values()) > log(100)
    assert sum(x["order"] for x in result["ordinary"].values()) == 1
    assert not any(x["gain"] for x in result["ordinary"].values())


def test_omitted_channels_and_direct_read():
    count = 0
    for name, seed, s, j, arm in acquire.load():
        i, t, h = arm
        tape = {k: t[k] for k in ("lab", "lo", "hi")}
        p = trace.probabilities((i, tape, np.zeros_like(h)), j, relay=name == "relay")
        verify_signs(
            arm, p, np.random.default_rng([seed, 638]).random(np.count_nonzero(h))
        )
        if s and name == "relay":
            assert abs(p[-1, 9] - clock.theory(8, s)[0, j]) < 1e-10
        if s and name == "reply":
            if s == -1:
                minus = p
            else:
                np.testing.assert_allclose(minus, p, atol=1e-10, rtol=0)
        count += 1
    assert count == 280


def test_return():
    r = return_path.report()
    assert r == saved("return")
    assert r["sends"] == [6, 4, 4, 6] and r["changed"] == 2 and r["max_error"] < 1e-9
    for key, _, j, arm in return_path.load():
        p = trace.probabilities(arm, j, origin=3)
        verify_signs(
            arm,
            p,
            np.random.default_rng([2025012, 638]).random(np.count_nonzero(arm[2])),
        )
        assert abs(p[2, 5] - r["plus"][j]) < 1e-10


def test_fresh():
    r = fresh.report()
    assert r == saved("fresh")
    for k in ("sign", "transfer"):
        low, high = r[k + "_limits"]
        assert low <= r[k + "_changes"] <= high
    assert r["max_error"] < 1e-9
    for _, pair, j, arm in fresh.load():
        p = trace.probabilities(arm, j, origin=3)
        h = arm[2]
        previous = np.count_nonzero(h[:2])
        n = np.count_nonzero(h[:3])
        a = np.random.default_rng([2025012, 638]).random(n)
        b = np.random.default_rng([202612202, pair, 0]).random(
            1 + np.count_nonzero(h[3:])
        )
        a[previous + 1] = b[0]
        verify_signs(arm, p, np.r_[a, b[1:]])


def test_route_with_no_prior_read():
    with np.load(acquire.DATA, allow_pickle=False) as f:
        i, t, h = packet.unpack(f, "relay-2025012-1")
    w = front._words(i)
    path = [3]
    for k in range(3):
        for a, b in front._contacts(t["lab"][k]):
            if path[-1] not in (a, b):
                continue
            c = w[k, a, list(t["lab"][k, a]).index(b)]
            if c // 27 != c // 3 % 3:
                path.append(a + b - path[-1])
        assert bool(h[k, path[-1]]) == (k == 2)
    assert path == [3, 8, 17, 12, 13, 14, 19, 5]


def test_runner_and_law_boundary():
    result = run_unison.run("unison_relay", level=0, seed=2025012, observer=5)
    with np.load(acquire.DATA, allow_pickle=False) as f:
        _, _, h = packet.unpack(f, "relay-2025012-1")
    assert [a["hand"] for a in result["records"]] == h[:, 5].tolist()
    with pytest.raises(ValueError):
        packet.records.check(*({"law": law.LAW}, {"law": np.array(law.LAW)}))
    with pytest.raises(ValueError):
        law.check({"law": "unison_reply"}, {"law": np.array("unison_reply")})


def test_paired_interventions():
    from . import signal_pair

    result = signal_pair.report()
    assert result == saved("signal")
    assert result["max_error"] < 1e-9
    for key, arm in signal_pair.load():
        row = result["rows"][key]
        first = key == "+-"
        assert row["gains"] == ([0, -1] if first else [-1, 0])
        assert row["outgoing_words"] == ([40, 28] if first else [28, 40])
        assert row["visits"] == ([14, 5, 9] if first else [5, 14, 9])
        h = arm[2]
        n = np.count_nonzero(h[:3])
        u = np.random.default_rng([2025012, 638]).random(n)
        u[[n - 4, n - 1]] = [0.01 if s == "+" else 0.99 for s in key]
        late = np.random.default_rng([202612202, 2, 0]).random(
            np.count_nonzero(h[3:]) + 1
        )
        verify_signs(arm, trace.probabilities(arm, origin=3), np.r_[u, late[1:]])


def test_ruler():
    from . import ruler

    r = ruler.report()
    assert r["components"] == 336
    np.testing.assert_allclose(
        r["intervals"], saved("ruler")["intervals"], rtol=0, atol=1e-12
    )
    assert r["intervals"][0][0] < 1 / 9 < r["intervals"][0][1]
    assert r["routes"]["direct"]["advantage_one"] > log(100)
    assert r["routes"]["direct"]["advantage_two"] < log(100)
    assert r["routes"]["via_19"]["advantage_two"] > log(100)
    assert 0.2 < r["upper"] < 0.3


def test_optical_comparison():
    from math import acosh, sqrt
    from . import optical

    r = optical.report()
    unit = saved("signal")["chart"]
    assert abs(unit["direct"] - 2 / sqrt(3)) < 1e-12
    assert abs(unit["via_19"] - 2 * sqrt(2 - 2 * sqrt(5) / 3)) < 1e-12
    for k, m in (("direct", 1), ("via_19", 2)):
        for budget in (1, 2):
            row = r["limits"][k][str(budget)]
            c = row["density_ordered"]
            assert c >= row["radial_nec"]
            assert (
                abs(c - saved("optical")["limits"][k][str(budget)]["density_ordered"])
                < 1e-10
            )
            if c == 0:
                assert row["periods"] <= budget
                continue
            # Check the hyperboloid inner product independently of asinh.
            a = r["radius"] * sqrt((1 - c) / c)
            chord = r["radius"] * unit[k] / m
            assert abs(m * a * acosh(1 + chord**2 / (2 * a * a)) - budget) < 1e-9
