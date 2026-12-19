"""Check the curl sign, the measured sums, and all the exploratory comparisons."""

from math import erfc, sqrt

import numpy as np

from ...unison_loom import reader, connection
from ...chime import ports
from . import negative as n


def saved():
    return n.json.loads((n.HERE / "negative.json").read_bytes())


def sample():
    job = next(j for j in n.sample() if j[1] == "L2-826093")
    _, info, tape = n.source.extract(job)
    return info, tape


def test_magnetic_second_difference():
    info, tape = sample()
    m = reader.layout(info)
    use, approved = n.hexagons(info["faces"])
    edges = [[] for _ in m.pair]
    for corners, ids, flips in m.rings:
        for f, row, flip in zip(corners, ids, flips, strict=True):
            for i, rev in zip(row, flip, strict=True):
                edges[i].append((int(f), bool(rev)))
    assert all(len(v) == 2 for v in edges)
    # Reconstruct a signed incidence matrix using the face conventions.
    # Some loops may be reversed, which changes neither their real trace nor
    # the second derivative. A consistent orientation gives one lost constant.
    raw = np.zeros((m.corners, len(edges)), int)
    for edge, pair in enumerate(edges):
        a, b = sorted(f for f, rev in pair)
        raw[a, edge], raw[b, edge] = 1, -1
    assert np.linalg.matrix_rank(raw) == m.corners - 1
    assert np.all(raw.sum(0) == 0)
    remap = use.cumsum() - 1
    matched = [e for e in range(len(edges)) if np.count_nonzero(raw[use, e]) == 2]
    adj = np.array([np.flatnonzero(raw[:, e]) for e in matched])
    np.testing.assert_array_equal(remap[adj], approved)
    # Use a distinct implementation of the opening rotation and loop products.
    setup, z, gain = n.inputs(info, tape)
    U = reader.pulses(ports.H[m.port], z * np.sqrt(1 / 3) / 2)
    reports, _ = reader.loops_and_gradient(m, U)
    chi = n.predict(setup, z, gain[:2])[0]
    np.testing.assert_allclose(n.meter(reports[None])[0], chi, rtol=0, atol=1e-12)
    h = 1e-3
    pred = chi[adj].sum(1)
    for i in (pred.argmin(), pred.argmax()):
        e = matched[i]

        def value(x):
            links = U.copy()
            links[e] = U[e] @ np.diag(np.exp(x * connection.Y.diagonal()))
            report, _ = reader.loops_and_gradient(m, links)
            return -report[adj[i]][:, [0, 2]].sum() / 5

        measured = (value(h) - 2 * value(0) + value(-h)) / h**2
        np.testing.assert_allclose(measured, pred[i] / 6, atol=1e-7, rtol=0)


def test_weights_and_readings():
    info, tape = sample()
    # A missing or scrambled target cannot change the forecast.
    masked = {k: tape[k][:1] for k in ("lo", "hi")}
    setup, z, gain = n.inputs(info, masked)
    use, edges = n.hexagons(info["faces"])
    f = n.predict(setup, z, gain[:24])[:, use]
    a, b = (tape["rate"][:24, use, i] for i in (0, 2))
    y = 0.4 * a / 3 + 0.6 * b / 2
    np.testing.assert_allclose(n.VAR, 3 * ((0.4 / 3) ** 2 + (0.6 / 2) ** 2))
    record = saved()["cases"]["L2-826093"]["windows"]["24"]
    for name in ("sorted", "adjacent"):
        total = check = squared = 0.0
        count = 0
        for prediction, detector in zip(f, y, strict=True):
            if name == "sorted":
                pairs = np.argsort(prediction, kind="stable").reshape(-1, 2)
            else:
                pairs = edges
            weights = np.zeros(len(prediction))
            for j, k in pairs:
                w = -(prediction[j] + prediction[k]) / 2
                if w > 0:
                    count += 1
                    weights[j] += w
                    weights[k] += w
                    total += w * (detector[j] + detector[k])
                    check += 2 * w
            squared += sum(weights**2)
        item = record[name]
        assert count == item["pairs"]
        np.testing.assert_allclose(
            [total / check, sqrt(squared * n.VAR) / check],
            [item["observed"], item["se"]],
            rtol=0,
            atol=1e-7,
        )


def test_bounds():
    result = saved()
    assert result["tests"] == len(result["cases"]) * 15
    assert np.isclose(result["tests"] * erfc(result["limit"] / sqrt(2)), 0.01)
    for key, r in result["cases"].items():
        assert r["hexagons"] == (150 if key.startswith("L2") else 630)
        estimates = [item for group in r["windows"].values() for item in group.values()]
        estimates.extend(r["lag"].values())
        for item in estimates:
            assert np.isclose(item["observed"] / item["se"], item["z"])
            assert np.isclose(
                item["high"] - item["low"], 2 * result["limit"] * item["se"]
            )
        assert all(g["uniform"]["low"] > 0 for g in r["windows"].values())
        assert all(x["high"] > 0 for x in r["lag"].values())
        if key.startswith("L3"):
            assert r["windows"]["24"]["sorted"]["high"] < 0
            assert r["windows"]["128"]["adjacent"]["high"] < 0
