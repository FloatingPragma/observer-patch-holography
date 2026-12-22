"""Clock isolation, projected controls and pinned summaries for the local forecasts."""

from hashlib import sha256
import json

import numpy as np

from . import bands, focus, held, local, read

HERE = read.HERE
DIGEST = "b3242a1460dc29018641337cb3be74ef9de99b6ead76ca40131b04e2af35a7c2"


def test_never_uses_future():
    # Synthetic marker changes check access to future labels, not the law.
    rng = np.random.default_rng(55)
    f = rng.normal(size=(150, 6))
    close = rng.normal(size=f.shape)
    rate = rng.normal(size=f.shape + (4,))
    copied = local.predict(rate, close, f)
    for index in (128, 135, 146):
        alt = []
        for v in (rate, close, f):
            x = v.copy()
            x[index:] = rng.normal(size=x[index:].shape)
            alt.append(x)
        new = local.predict(*alt)
        through = index - 128 + 1
        for name, values in copied.items():
            np.testing.assert_allclose(
                values[:through], new[name][:through], atol=1e-12
            )
            if name != "zero":
                assert not np.allclose(values[through:], new[name][through:])
    x = local.features(rate, local.advance(close, f), f, "full")
    # First prediction, inputs at 96..127 and observed targets at 97..128.
    A = x[95:127].reshape(-1, 29)
    B = (rate[96:128] @ [0, 0.4, 0, -0.6]).ravel()
    coef = np.linalg.lstsq(
        np.vstack((A, np.sqrt(len(A) * 0.01) * np.eye(29))),
        np.r_[B, np.zeros(29)],
        rcond=None,
    )[0]
    np.testing.assert_allclose(copied["full"][0], x[127] @ coef, atol=1e-12)


def test_freeze_and_holdout():
    path = HERE / "held_l3"
    manifest = path / "manifest.json"
    data = json.loads(manifest.read_bytes())
    assert sha256(manifest.read_bytes()).hexdigest() == DIGEST
    assert data["frozen"] == {
        k: sha256((HERE / k).read_bytes()).hexdigest() for k in held.PINS
    }
    assert list(data["cases"]) == [held.KEY]
    meta = data["cases"][held.KEY]
    assert meta["strict"] == 187 and meta["writes"] == 1717
    left, right = json.loads((path / "receipts.json").read_bytes())[held.KEY]
    assert [left["receiver"], right["receiver"]] == [0, 1279]
    assert [left["seal"], right["seal"]] == [1765, 1761]
    assert (
        left["active_sha256"]
        == right["active_sha256"]
        == "7403e0c25fe144c8cd69136dcf5f1dbeef88a0937c0379044e09404eb266d08a"
    )
    report = json.loads((HERE / "held.json").read_bytes())
    assert report["manifest"] == DIGEST and report["alpha"] == bands.ALPHA == 0.0001
    row = report["reading"]
    assert (row["first"], row["last"]) == (129, 1716)
    assert [p["rank"] for p in row["panels"]] == [
        "all",
        15,
        3,
        8,
        15,
        27,
        63,
        144,
        261,
        501,
    ]
    assert [p["cutoff"] for p in row["panels"][3:]] == list(bands.CUTS)

    def wins(c):
        return all(c[k]["gain"] > c[k]["width"] for k in ("magnetic", "electric"))

    for p in row["panels"]:
        tests = p["comparisons"]
        assert [(x["first"], x["second"]) for x in tests] == local.PAIRS
        assert (wins(tests[0]) and wins(tests[1])) == (
            p["rank"] == "all" or p["rank"] >= 63
        )
        assert wins(tests[2]) == (p["rank"] in ("all", 501))
        assert not wins(tests[3])
    assert row["panels"][1]["comparisons"] == row["panels"][4]["comparisons"]


def test_observed_local():
    r = json.loads((HERE / "local.json").read_bytes())
    assert r["plan"] == sha256((HERE / "LOCAL_PLAN.md").read_bytes()).hexdigest()
    assert r["alpha"] == local.ALPHA == 0.01 / 60
    for key, n in (("long", 4388), ("short", 514)):
        row = r[key]
        assert row["first"] == 129 and row["last"] == n - 1
        for p in row["panels"]:
            for i, t in enumerate(p["comparisons"]):
                assert (t["first"], t["second"]) == local.PAIRS[i]
                decision = all(
                    t[name]["gain"] > t[name]["width"]
                    for name in ("magnetic", "electric")
                )
                assert decision == (p["rank"] == "all" and (key == "long" or i != 3))


def test_offset_and_repeated_meter():
    rng = np.random.default_rng(56)
    x = rng.normal(size=(71, 4))
    w = rng.normal(size=(70, 4))
    out = focus.bound(x, w)
    expected = 2 * np.sum(w * w) - 2 * np.sum(w[1:] * w[:-1])
    np.testing.assert_allclose(out["norm"], expected)
    np.testing.assert_allclose(out["contrast"], np.sum(w * np.diff(x, axis=0)))
    np.testing.assert_allclose(
        out["contrast"], focus.bound(x + rng.normal(size=4), w)["contrast"]
    )
    assert out["apertures"] == x.size and out["edges"] == w.size
    assert focus.bound(x, w * 0)["per_aperture"] is None
