"""Check L3 summary consistency only. The full second delivery uses audit_l3.py."""

from hashlib import sha256
import json

import numpy as np
import pytest
from scipy.stats import norm

from .. import records
from ..hands import read as baseline
from ..turn_test.test_signs import static
from . import audit_l3, hand, joint, larger
from .test_sources import HERE, ROOT, PIN

MANIFEST = "b537b7c7930e04c5d92b740ccbe51511eab2c59e12231c3d64ddc5dd0d1831d2"
SEALS = "f9501b9de64ef44b63520f30a6ebb1c20b5b9a33a5fbea7413be84e0f6d49204"


def load(path, expected=None):
    raw = path.read_bytes()
    if expected:
        assert sha256(raw).hexdigest() == expected
    return json.loads(raw)


def check_hand(row):
    assert row["prefix"] == 22 and row["unmoved"] == 0
    assert 0 <= row["alias"] < 1e-9
    assert np.isclose(row["limit"], np.log(300))
    z = (row["loss"] - row["mean"]) / row["sd"]
    np.testing.assert_allclose(z, row["standardized"])
    expected = [row[name]["advantage"] for name in hand.read.NAMES]
    assert len(row["controls"]) == 2
    for control in row["controls"]:
        delta = np.subtract(control["ratios"], expected)
        assert np.max(abs(delta)) == control["max_log_change"] < 0.01
        assert 0 <= control["max_error"] < 1e-5
        np.testing.assert_array_equal(
            np.greater(control["ratios"], row["limit"]),
            np.greater(expected, row["limit"]),
        )


def test_stored_l3():
    root = HERE / "level3"
    manifest = load(root / "manifest.json", MANIFEST)
    key = larger.KEY
    assert key == "shuttle/L3-717002/quiet" and list(manifest["cases"]) == [key]
    for name, path in (
        ("joint_plan", HERE / "L3_PLAN.md"),
        ("plan", HERE.parent / "PLAN.md"),
    ):
        assert manifest[name] == sha256(path.read_bytes()).hexdigest()
    archive = manifest["cases"][key]
    assert set(archive["files"]) == {"home.json", "pass.npz", "versions.npz"}
    left, right = load(root / "receipts.json", SEALS)[key]
    assert [left["receiver"], right["receiver"]] == [0, 1279]
    assert left["active_sha256"] == right["active_sha256"]
    assert left["local_sha256"] != right["local_sha256"]
    for seal in (left, right):
        assert seal["last_repair"] == archive["writes"] < seal["last_receipt"]
        assert seal["seal"] == seal["last_receipt"] + 1

    field = load(HERE / "joint.json")
    signs = load(HERE / "hand.json")
    assert field["key"] == key and field["manifest"] == signs["manifest"] == MANIFEST
    row = field["reading"]
    assert row["writes"] == 4388 == archive["writes"]
    gains = row["sources"]
    assert gains["counts"] == [25334, 25337, 126]
    assert gains["counts"][2] < archive["strict"] == 191  # First write excluded.
    assert joint.ALPHA == 0.01 / 15
    for name in ("total", "plus", "minus", "loss", "lag"):
        g = gains[name]
        lo, hi = g["interval"]
        assert g["se"] > 0
        tails = norm.sf(np.abs(np.subtract([lo, hi], g["value"])) / g["se"])
        np.testing.assert_allclose(tails, 0.01 / 30, rtol=1e-10)
        native = float(name != "lag")
        assert lo < native < hi
        assert (lo < 1 - native < hi) == (name == "loss")
    assert np.isclose(30 * np.exp(-0.5 * row["limit"] ** 2), 0.01)
    for name in ("nominal", "zero", "reverse", "late", "omit"):
        z = np.abs(row["phase"][name])
        np.testing.assert_array_equal(z > row["limit"], [name != "nominal"] * 2)

    r = signs["reading"]
    check_hand(r)
    assert (r["signs"], r["moved"]) == (5220, 5127)
    for name in hand.read.NAMES:
        assert r[name]["expected"] > 0 and r[name]["advantage"] > r["limit"]
        assert r[name]["separated"] == (1081 if name == "arbitrary" else r["moved"])


def test_small_delivery():
    key = "shuttle/L1-990066/quiet"
    pin = load(ROOT / "manifest.json", PIN)["cases"][key]
    info, tape, hands, seals = records.receive(ROOT, key, pin)
    assert seals == load(ROOT / "receipts.json")[key]
    assert info["passes"] == 25
    with pytest.raises(ValueError, match="complete neutral L3"):
        joint.decode(info, tape)
    # Exercise both current calculations with the actual L1 survey.
    source = joint.sources.gains(info, tape, joint.ALPHA, 1, info["passes"])
    audit_l3.audit_gains(info, tape, source)

    d = tape["lo"][:22] - tape["hi"][:22]
    p, mask, moved = baseline.predict(info, tape["lab"], d)
    low, high = static(info, tape, d).T
    keep = np.where(mask)[0] > 0
    p = p[keep, 0]
    q = np.clip(p, low[keep], high[keep])
    positive = hands[:22][mask][keep] == 1
    ratio = np.where(positive, p / q, (1 - p) / (1 - q))
    r = hand.examine(info, tape, hands)
    check_hand(r)
    assert r["signs"] == len(p) and r["moved"] == int(moved[keep].sum())
    np.testing.assert_allclose(
        np.log(ratio).sum(), r["arbitrary"]["advantage"], atol=1e-9
    )
    # Poison ignored outcomes and remove every unused measurement.
    changed = hands.copy()
    changed[0] *= -1
    changed[22:] *= -1
    allowed = dict(lab=tape["lab"], lo=tape["lo"][:22], hi=tape["hi"][:22])
    assert hand.examine(info, allowed, changed) == r


def test_repeat_summary():
    root = HERE / "level3_repeat"
    digest = "d30b4c6d358bd87cd6df896b75ad78e8cae77994a677c033920d5d2284e808e5"
    m = load(root / "manifest.json", digest)
    key = "shuttle/L3-818010/quiet"
    assert (
        m["repeat_plan"] == sha256((HERE / "REPEAT_PLAN.md").read_bytes()).hexdigest()
    )
    r = load(HERE / "replicate.json")
    assert r["manifest"] == digest and r["key"] == key
    case = m["cases"][key]
    assert case["writes"] == r["field"]["writes"] == 514
    assert case["strict"] == 166
    left, right = load(
        root / "receipts.json",
        "1891cf9790a8b13239f5d269a6743f967e839bf1583bc061fe3a044b5b4b3661",
    )[key]
    assert [left["receiver"], right["receiver"]] == [0, 1279]
    assert left["active_sha256"] == right["active_sha256"]
    assert [left["seal"], right["seal"]] == [562, 558]
    x = r["field"]
    assert x["sources"]["counts"] == [5745, 5736, 117]
    for name in ("total", "plus", "minus", "loss", "lag"):
        g = x["sources"][name]
        lo, hi = g["interval"]
        np.testing.assert_allclose(
            norm.sf(abs(np.array([lo, hi]) - g["value"]) / g["se"]), 0.01 / 30
        )
        assert lo < int(name != "lag") < hi
        assert (lo < int(name == "lag") < hi) == (name == "loss")
    for name, values in x["phase"].items():
        np.testing.assert_array_equal(
            np.abs(values) > x["limit"], [name not in {"nominal", "late"}] * 2
        )
    h = r["hand"]
    check_hand(h)
    assert h["signs"] == 4339 and h["moved"] == 4229
    assert min(h[k]["advantage"] for k in hand.read.NAMES) > h["limit"]
    assert r["mixed"]["labels"] == r["mixed"]["trimmed_labels"] == 0
    assert r["mixed"]["first_retained"] < 0 and r["mixed"]["last_excluded"] is None
