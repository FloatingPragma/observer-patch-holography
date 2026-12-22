"""Check summaries and basis invariance. The archive audit is in audit_smooth."""

from hashlib import sha256
import json

import numpy as np
from scipy.stats import chi2

from . import smooth
from .test_joint import HERE


def test_summaries():
    data = json.loads((HERE / "smooth.json").read_bytes())
    duration = json.loads((HERE / "duration.json").read_bytes())
    assert data["alpha"] == smooth.ALPHA == 0.01 / 62
    assert data["plan"] == sha256((HERE / "SMOOTH_PLAN.md").read_bytes()).hexdigest()
    for key, folder, size in [
        ("long", "level3", 4388),
        ("short", "level3_repeat", 514),
    ]:
        digest = sha256((HERE / folder / "manifest.json").read_bytes()).hexdigest()
        assert data[key + "_digest"] == digest == duration[key + "_digest"]
        r = data[key]
        assert r["tail"] < smooth.ALPHA
        np.testing.assert_allclose(
            chi2.sf(r["scalar"], size * 5), r["tail"], atol=1e-16
        )
        assert len(r["rows"]) == 5
        seq = r["rows"][1:]
        assert [r["last"] for r in seq] == [size * i // 4 for i in range(1, 5)]
        assert seq[0]["bands"][0]["lower"] > seq[-1]["bands"][0]["upper"]
        for p in r["rows"]:
            np.testing.assert_allclose(p["tail"], chi2.sf(p["scalar"], 5), atol=1e-16)
            assert p["tail"] < smooth.ALPHA
            for rank, b in zip(smooth.RANKS, p["bands"], strict=True):
                assert (
                    b["rank"] == rank
                    and r["spectrum"][rank + 1] - r["spectrum"][rank] > 1e-7
                )
                np.testing.assert_allclose(
                    [b["lower"], b["upper"]],
                    [b["smallest"] - b["error"], b["largest"] + b["error"]],
                )
                assert (b["lower"] <= 0) == (
                    key == "long" and p == seq[-1] and rank > 15
                )
    assert duration["long_start"]["score"] < 0 < duration["long_end"]["score"]
    assert duration["short"]["score"] < 0


def test_rotations_and_scalar_control():
    # Algebraic control only. No synthetic history used as evidence.
    rng = np.random.default_rng(47)
    u = np.linalg.qr(rng.normal(size=(642, 3)))[0]
    v = u @ np.linalg.qr(rng.normal(size=(3, 3)))[0]
    m = np.r_[np.full(12, 5), np.full(630, 6)]
    y = rng.normal(size=(40, 642))
    x = smooth.tracefree(y, m, u)
    z = smooth.tracefree(y, m, v)
    np.testing.assert_allclose(x @ x.T, z @ z.T, atol=1e-12)
    zero = smooth.tracefree(m[None, :] * rng.random((40, 1)), m, u)
    np.testing.assert_allclose(zero, 0, atol=1e-12)
    for name, val in smooth.panel(y, m, u).items():
        np.testing.assert_allclose(val, smooth.panel(y, m, v)[name], atol=1e-12)
    assert smooth.panel(np.full((300, 642), -0.5), m, u)["upper"] < 0
