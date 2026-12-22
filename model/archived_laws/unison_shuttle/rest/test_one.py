"""Recompute the selected contrast from receiver 0's delivered journal alone."""

from hashlib import sha256
import json

import numpy as np
from scipy.stats import norm

from ...unison_loom import balance
from .. import records
from .test_current import paths, projections
from .test_distance import geometry
from .test_rest import HERE, PIN, audit_contacts, audit_prices

KEY = "shuttle/L1-910326/quiet"


def receive_zero():
    root = HERE / "sample"
    raw = (root / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == PIN
    files = json.loads(raw)["cases"][KEY]["files"]
    folder = root / KEY
    assert all(
        sha256((folder / k).read_bytes()).hexdigest() == h for k, h in files.items()
    )
    log = json.loads((folder / "home.json").read_bytes())
    with np.load(folder / "pass.npz") as t, np.load(folder / "versions.npz") as v:
        info, tape, hands, seal = records.deliver(log, dict(t), dict(v), 0)
    assert seal["receiver"] == 0 and "seed" not in info
    return info, tape, hands, seal


def aperture(D, q, y):
    # Solve the singular normal equation in the mean-zero subspace, without
    # constructing the production whitening basis.
    dc = q - q.mean(0)
    w = np.linalg.lstsq(3 * D @ D.T, dc.T, rcond=None)[0].T
    np.testing.assert_allclose(w.sum(0), 0, atol=1e-12)
    np.testing.assert_allclose(w.sum(1), 0, atol=1e-12)
    edge = w @ D
    information = 3 * np.sum(edge**2)
    S = np.sum(edge * y)
    B = np.sum(w**2)
    L = S - 5 * np.sqrt(information)
    assert L > 0
    np.testing.assert_allclose(information, np.sum(w * q))
    # Equality case for the flux bound. The offset is arbitrary and remains
    # invisible to this contrast.
    tight = (L / B) * w
    floor = np.mean(np.sum(tight**2, axis=1))
    np.testing.assert_allclose(np.sum(w * (tight + np.arange(80))), L)
    return dict(I=information, S=S, B=B, L=L, floor=floor)


def test_one_receiver():
    info, tape, hands, seal = receive_zero()
    saved = json.loads((HERE / "one.json").read_bytes())
    assert seal == saved["seal"]
    out = saved["reading"]
    D = balance.design(info)[0]
    f, _, options, loads = audit_contacts(info, tape, D)
    i, j = 15, 127
    assert (-371, i, j, 1) in options
    q = loads[i - 1 : j] - 1
    assert len(q) == 113
    np.testing.assert_array_equal(q.argmin(1)[[0, -1]], [19, 75])
    np.testing.assert_array_equal(q.argmax(1)[[0, -1]], [45, 22])
    q0 = np.asarray(info["initial_loads"]) - 1
    y = (tape["lo"][i : j + 1] + tape["hi"][i : j + 1]) / 2
    tests, _ = projections(D, q0, q, y)
    z = {k: score / np.sqrt(variance) for k, (variance, score) in tests.items()}
    # Score every ordered rotation in this inbox without using a sibling run.
    perm, chord = geometry(info["faces"])
    rotations = {}
    pairs = 0
    for _, a, b, count in options:
        if count != 1:
            continue
        pairs += 1
        u, v = [[x.argmin(), x.argmax()] for x in loads[[a - 1, b - 1]]]
        if not (perm[:60, u] == v).all(1).any():
            continue
        prices = {}
        for name, methods in audit_prices(info, tape, D, f, a, b):
            value, var = methods["joint"]
            prices[name] = value - 5 * np.sqrt(var)
        rotations[a, b] = prices
    assert pairs == out["intervals"] and len(rotations) == out["rotations"]
    np.testing.assert_allclose(out["family_upper"], 16 * pairs * norm.sf(5))
    assert max(rotations, key=lambda r: min(rotations[r].values())) == (i, j)
    work = rotations[i, j]
    paths(info, tape["lab"], hands, dict(out["tracks"], i=i, j=j, moves=371))
    for sign, loc in [("plus", q.argmax(1)), ("minus", q.argmin(1))]:
        radius = np.linalg.norm(out["positions"][sign], axis=1)
        np.testing.assert_allclose(radius, chord[0, loc] / 32, atol=1e-10)
    bounds = aperture(D, q, y)
    np.testing.assert_allclose([bounds["I"], bounds["S"]], tests["motion"])
    bounds.update(energy_area=bounds["floor"] / 2, focusing=2 * bounds["floor"] / 3)
    assert (out["i"], out["j"], out["moves"]) == (i, j, 371)
    for key, expected in [("work", work), ("z", z), ("aperture", bounds)]:
        for name, value in expected.items():
            np.testing.assert_allclose(out[key][name], value, rtol=1e-10, atol=1e-10)
