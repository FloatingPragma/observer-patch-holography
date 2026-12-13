"""Compare the recoil on incoming and captured outgoing preparations."""

import json
from pathlib import Path

import numpy as np

from . import after_kick as a

d = json.loads(Path(a.__file__).with_suffix(".json").read_bytes())


def test_replay():
    a.verify(a.read(), d)


def test_aligned_pair_and_reference():
    # Any phases on the captured spectator cancel from the two-arm comparison.
    x, _ = a.k.address()
    rng = np.random.default_rng(1504)
    pair = a.p.unit(rng.normal(size=(len(x), 3)) + 1j * rng.normal(size=(len(x), 3)))
    w = pair * np.exp(1j * np.array([1.0, -2.0, 0.5]))
    panel = a.columns(pair, 1)
    for row, control in zip(panel["stops"], a.columns(w, 1)["stops"], strict=True):
        assert row == control
    # Independent priority replay for the three components of this mixed input.
    u = np.exp(1j * x[:, None] * a.k.K) * pair
    y = np.column_stack(
        [a.p.flight(a.p.unit(v), 2, 32) * np.linalg.norm(v) for v in u.T]
    )
    data = panel["stops"][-1]["readings"][1]
    for phase, freq in zip((1, -1, -1j, 1j), data["ports"], strict=True):
        assert abs(np.linalg.norm(u + phase * y) ** 2 / 4 - freq / a.UNIT) < 1e-9
    assert abs(x @ (abs(y) ** 2).sum(axis=1) - data["centre"] / a.UNIT) < 1e-9


def test_response():
    assert d["pitch"] == a.k.K == 0.06
    assert [(r["tag"], r["d"]) for r in d["outgoing"]] == [
        ("compact", 0.58),
        ("split", 0.58),
        ("compact", 0.86),
    ]
    before = {name: a.infer(r) for name, r in d["incoming"].items()}
    prior = json.loads(Path(a.k.__file__).with_suffix(".json").read_bytes())
    full = np.array(prior["trials"][0]["stops"])
    ref = full[np.array(a.STOPS) - 1]
    np.testing.assert_allclose(before["compact"][:, :3], ref[:, :3], atol=2e-6, rtol=0)
    for row in d["outgoing"]:
        mu = row["accept"] / a.UNIT
        assert mu > 0.983
        for t in row["stops"]:
            for j in t["readings"]:
                assert 0 <= j["close"] <= row["accept"]
                for i in [0, 2]:
                    assert abs(sum(j["ports"][i : i + 2]) - row["accept"]) <= 1
        assert len({r["centre"] for r in row["stops"][0]["readings"]}) == 1
        y = a.infer(row)
        assert y[:, 3].min() > 0.953
        if row["tag"] == "compact":
            assert y[:, 4].min() > 0.9977
            assert np.max(abs(y[:, 1:3] - before["compact"][:, 1:3])) < 0.00007
            assert np.max(abs(y[0, 1:3] + 0.06964)) < 0.00002
            assert abs(y[-1, 1] + 0.25) < 0.0002
            assert abs(y[-1, 2] + 0.2482) < 0.00005
        else:
            assert (
                max(r["close"] / a.UNIT for t in row["stops"] for r in t["readings"])
                < 0.004
            )
            assert np.max(abs(y[0, 1:3] + 0.248)) < 0.0005
            assert abs(y[-1, 1] + 0.25) < 0.004
            assert abs(y[-1, 2] + 0.2267) < 0.00001


def test_stored_probe_and_gap():
    prior = json.loads(Path(a.o.__file__).with_suffix(".json").read_bytes())
    for r, old in zip(d["outgoing"], prior["results"], strict=True):
        ports = r["stops"][1]["readings"][0]["ports"]
        z = complex(ports[0] - ports[1], ports[2] - ports[3]) / a.UNIT
        panel = old["panels"][1]
        assert panel["minimum_gap"] == 10
        assert abs(z - complex(*panel["marked"]["overlap"])) < 2e-9
    # For the first outgoing kick, directly verify the rank filter and
    # transfer to an orthogonal record of z on a small basis example.
    z = np.zeros(1313400, dtype=complex)
    xy = 1 + 4 * 3 // 2
    for i in (13, 14, 15):
        z[i * (i - 1) * (i - 2) // 6 + xy] = (1j) ** i
    m = a.window(z)
    assert np.count_nonzero(m) == 2
    assert m[xy, 14] == -1 and m[xy, 15] == -1j


def test_infinitesimal_identity():
    # Directly differentiate endpoint amplitudes independently of the
    # commutator proof. Use a small path with both exact and imperfect returns.
    n = 7
    x = a.k.address(n)[0]
    u = (a.k.layer(n, 1) @ a.k.layer(n, 0)).toarray()
    _, vec = np.linalg.eig(u)
    seed = a.p.unit(vec[:, 0])
    shift = u.conj().T @ (x[:, None] * u) - np.diag(x)
    correction = shift * (x[None, :] - x[:, None]) - shift @ shift
    for t in (0, 0.17):
        v = seed * np.exp(1j * t * x)
        w, first, second = (u @ (v * x**j) for j in range(3))
        z = np.vdot(v, w)
        dz = 1j * np.vdot(v, first - x * w)
        ddz = np.vdot(v, 2 * x * first - second - x**2 * w)
        phase = -np.imag(ddz / z - (dz / z) ** 2)
        slope = -2 * np.vdot(x * w, first).imag
        mean = np.vdot(w, x * w).real - np.vdot(v, x * v).real
        if t == 0:
            assert abs(abs(z) - 1) < 1e-12 and abs(phase - slope) < 1e-12
        else:

            def sd(b):
                y = b @ v
                return np.linalg.norm(y - np.vdot(v, y) * v)

            r = np.sqrt(1 - abs(z) ** 2) / abs(z)
            bound = (
                r * (sd(correction) + 2 * abs(mean) * sd(shift)) + (r * sd(shift)) ** 2
            )
            assert abs(phase - slope) <= bound + 1e-12
