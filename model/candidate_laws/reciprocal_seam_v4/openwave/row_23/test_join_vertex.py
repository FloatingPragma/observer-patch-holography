"""Independent six-word check, local phase inversion and held travelling result."""

import json
import numpy as np
from scipy.linalg import expm
from . import join_vertex as j, threshold_split as t

DATA = json.loads(j.OUT.read_bytes())
PILOTS = json.loads(j.v.OUT.read_bytes())["trials"]
G = np.pi / 4


def test_midpoint_and_receipt():
    actual = j.report()
    for x, y in zip(actual.pop("trials"), DATA["trials"], strict=True):
        assert x["field"] == y["field"]
        for name in ("join", "wait"):
            for key in ("direct", "crossed"):
                assert abs(np.array(x[name][key]) - y[name][key]).max() <= 1
        f = x["field"]
        h, join, _ = t.operators(f)
        # Within each one-transfer word both flanking pairs are unequal.
        cost = np.diag(h).copy()
        cost[1:5] -= 2 * G
        expected = expm(-1j * (np.diag(cost) + G * (np.eye(6) - join)))
        unit, _ = j.contact(f, -3 - f)
        ids = [0, 1, 2, 9, 10, 65]
        np.testing.assert_allclose(unit[np.ix_(ids, ids)], expected, atol=2e-14, rtol=0)
    assert actual == {k: d for k, d in DATA.items() if k != "trials"}


def test_predictions():
    for r, b in zip(DATA["trials"], PILOTS, strict=True):
        assert r["field"] == b["field"]
        measured = j.local(r)
        a, c = measured[:2]
        raw = j.extract(r["join"]["direct"])
        assert abs(raw[:, 1]).min() > 0.0176
        assert abs(a * a - c).min() > 0.497
        detuning = -np.angle(a * a - c) / 2 - G
        assert abs(detuning.sum() / 9 - 1 / 108) < 4e-12
        w = np.hypot(G, detuning)
        n = np.array(DATA["stops"])[:, None]
        pred = np.exp(-1j * n * (G + detuning)) * (
            np.cos(n * w) + 1j * detuning / w * np.sin(n * w)
        )
        np.testing.assert_allclose(measured, pred, rtol=0, atol=2e-10)
        q = pred[-1].prod()
        assert abs(q) > 0.9992 and 0.327 < -np.angle(q) < 0.333
        pilot = j.v.matrix(b, "pilot")
        assert np.linalg.norm(pilot, 2) < 0.29
        for name in ("join", "wait"):
            m = j.extract(r[name]["crossed"])
            s = np.linalg.svd(m, compute_uv=False)
            assert s[0] < 1 and s[2] < 3e-12
            assert abs(pilot.conj().T @ m @ pilot.conj().T).min() > 0.0032
            if name == "join":
                assert 0.02156 < s[1] < 0.02385
                # A phase-insensitive mark of the launch destroys the harmonic.
                bank = np.array(r[name]["crossed"])
                erased = np.repeat(bank.mean(axis=2, keepdims=True), 4, axis=2)
                assert abs(j.extract(erased)).max() < 1e-13
            else:
                assert s[1] < 3e-12
        mixed = j.mobile(r, b)
        np.testing.assert_allclose(mixed[1:, 1:], q, rtol=0, atol=1e-9)
        scale = np.fft.fft2(-np.angle(mixed)) / 64
        np.testing.assert_allclose(scale[1:, 1:], -np.angle(q) / 64, rtol=0, atol=2e-10)
