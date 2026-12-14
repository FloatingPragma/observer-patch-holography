"""Check the price bounds and two competing instruments independently."""

import json
import numpy as np
import pytest
from . import price_disturbance as m


def test_receipt():
    stored = json.loads((m.HERE / "price_disturbance.json").read_bytes())
    live = m.run()
    for k in ("sha256", "manifest", "holder", "low_limit", "high_limit"):
        assert live[k] == stored[k]
    assert live["holder"] == 1557806848
    for name, lo, cap, upper, tag, split, gap in (
        ("N", 4e-7, 0.073, 0.193, 0.10, 0.554, 0.849),
        ("P", 1.57e-5, 0.026, 0.105, 0.061, 0.651, 1.072),
    ):
        d = live[name]
        assert len(d["offsets"]) == len(stored[name]["offsets"]) == 4
        for row, rec in zip(d["offsets"], stored[name]["offsets"], strict=True):
            assert row == pytest.approx(rec, abs=1e-14, rel=0)
            assert row["required_first_disagreement"] > lo
        for k in d.keys() - {"offsets"}:
            assert d[k] == pytest.approx(stored[name][k], abs=1e-14, rel=0)
        assert d["loss_cap"] < cap and d["gap_cap"] < upper and d["tag_floor"] > tag
        assert d["split_price"] > split and d["gap_price"] > gap


def dilation(rates):
    # A sharp yes/no instrument with the measured two-line compression.
    a, b, x, y = np.array(rates) / 1e9
    z = x - (a + b) / 2 + 1j * ((a + b) / 2 - y)
    r = np.array([[a, z], [z.conjugate(), b]])
    vals, v = np.linalg.eigh(r)
    cross = (v * np.sqrt(vals * (1 - vals))) @ v.conj().T
    P = np.block([[r, cross], [cross, np.eye(2) - r]])
    assert np.linalg.norm(P @ P - P) < 1e-13
    return P


def test_two_records_and_unread_mark():
    rim, cuts = [
        json.loads((m.HERE / (key + ".json")).read_bytes())
        for key in ("rim_price", "singlet_cuts")
    ]
    for name in m.LIMITS:
        mult = m.LIMITS[name][0]
        for low, cut in zip(rim[name], cuts[name]["stops"], strict=True):
            r = np.kron(dilation(np.array(low[m.SITE]) * mult), np.eye(2))
            x = np.eye(8)[0]
            for phi in (0.001, 0.3, np.pi / 2):
                # |x2,0> -> |x1,1>, conserving the sum in gap units.
                v = np.eye(8)
                c, s = np.cos(phi), np.sin(phi)
                v[1:3, 1:3] = [[c, s], [-s, c]]
                F = np.diag([0, 1, 1, 2, 4, 5, 6, 7])
                assert np.array_equal(F @ v, v @ F)
                no = np.eye(8) - r
                wrong = sum(
                    np.linalg.norm(b @ v @ a @ x) ** 2 for a, b in ((r, no), (no, r))
                )
                z = abs(r[0, 2]) ** 2
                assert abs(wrong - 2 * (1 - c) * z) < 1e-14
                ratio = z * abs(v[1, 2]) ** 2 / wrong
                assert 0 < ratio <= 1
                if phi == 0.001:
                    assert ratio > 0.999999
            p = dilation(cut["split"])
            yes = p[:, 1]
            no = (np.eye(4) - p)[:, 1]
            marked = np.outer(yes, yes.conj()) + np.outer(no, no.conj())
            assert abs(marked[0, 0] - 2 * m.amplitude(cut["split"]) ** 2) < 1e-14
            assert abs(marked.trace() - 1) < 1e-14
