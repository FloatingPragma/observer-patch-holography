"""Recheck the fixed repeat comparisons from the last receiver's own delivery."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ..turn_test.predict import forecast
from . import audit_l3, audit_sign, replicate, test_compact

HERE = replicate.HERE
KEY = "shuttle/L3-818010/quiet"


def inbox(root, report):
    for name in ("manifest.json", "receipts.json"):
        assert (root / name).read_bytes() == (
            HERE / "level3_repeat" / name
        ).read_bytes()
    raw = (root / "manifest.json").read_bytes()
    assert report["manifest"] == sha256(raw).hexdigest()
    meta = json.loads(raw)
    assert meta["plan"] == sha256((HERE.parent / "PLAN.md").read_bytes()).hexdigest()
    assert list(meta["cases"]) == [report["key"]] == [KEY] == [replicate.KEY]
    row = meta["cases"][KEY]
    assert set(row["files"]) == {"home.json", "pass.npz", "versions.npz"}
    receipts = json.loads((root / "receipts.json").read_bytes())[KEY]
    assert [r["receiver"] for r in receipts] == [0, 1279]
    assert receipts[0]["active_sha256"] == receipts[1]["active_sha256"]
    assert all(
        r["last_repair"] == row["writes"] and r["seal"] == r["last_receipt"] + 1
        for r in receipts
    )
    info, tape, hands = replicate.open_inbox(root, 1279)
    assert "seed" not in info and info["passes"] == row["writes"]
    assert info["stop_flags"] == [3] * info["passes"] + [0]
    assert info["strict_repairs"] == row["strict"] == 166
    # Check the preparation rule separately. The seed is never passed to a reader.
    for seed in range(818001, 818011):
        x = np.random.default_rng(seed).integers(7, size=1280)
        assert ((x == 0).sum() == (x == 6).sum() > 0) == (seed == 818010)
    np.testing.assert_array_equal(
        info["initial_loads"], np.select([x == 0, x == 6], [0, 2], 1)
    )
    return info, tape, hands


def coexistence(rate, row):
    # Check all possible outcomes, including no rejection on this fresh run.
    y = (4 * rate[..., 0] + 9 * rate[..., 2]) / 30
    n, m = y.shape
    assert m == 642
    x = y + 0.002
    v = 97 / 300
    q = np.exp(v / 2)
    h = np.sin(x) * (q - q**4 * np.cos(x - 0.6)) + (q**4 - 1) * np.sin(0.6) / 2
    g = np.log(1 - h / 40).sum(axis=1)
    p = (y.sum(axis=1) - 1) / np.sqrt(m * v) - 0.5
    raw = np.minimum(g, p)
    score = raw.sum() - np.maximum(raw - 1, 0).sum()
    np.testing.assert_allclose(score, row["score"], atol=1e-9, rtol=1e-10)
    assert row["negative"] == np.count_nonzero((g <= p) & (g <= 1))
    assert row["positive"] == np.count_nonzero((p < g) & (p <= 1))
    assert row["ceiling"] == np.count_nonzero(raw > 1)
    threshold = np.log(588000000)
    assert row["labels"] - 1 < max(0, score - threshold) <= row["labels"]
    # Deleting the largest terms gives a lower bound for the complementary
    # sum at the true count. Verify the first crossing by partial selection.
    d = row["trimmed_labels"]
    assert row["labels"] <= d <= n
    if d:
        keep = n - d
        partition = np.partition(raw, keep)
        retained = partition[:keep].sum()
        previous = retained + partition[keep]
        assert previous > threshold
        np.testing.assert_allclose(previous, row["last_excluded"], atol=1e-9)
    else:
        assert row["last_excluded"] is None
        retained = raw.sum()
    assert retained <= threshold
    np.testing.assert_allclose(retained, row["first_retained"], atol=1e-9)


def hand(info, tape, hands, row):
    # Reuse the hand forecasts, score the withheld signs by direct log ratios.
    width = min(info["passes"], 22)
    assert row["prefix"] == width
    np.testing.assert_allclose(row["limit"], np.log(300))
    d = tape["lo"][:width] - tape["hi"][:width]
    shifted = d.copy()
    shifted[0] = np.nextafter(d[0], np.copysign(np.inf, d[0]))
    values, mask, moved = forecast(info, tape["lab"], d)
    controls = [forecast(info, tape["lab"], x, False) for x in (d, shifted)]
    np.testing.assert_array_equal(mask, abs(hands[:width]))
    take = np.nonzero(mask)[0] > 0
    assert row["signs"] == take.sum() and row["moved"] == (take & moved).sum()
    fixed = values[~(take & moved)]
    alias = np.max(abs(values[:, 0] - values[:, 4]), initial=0)
    still = np.max(abs(fixed[:, :1] - fixed[:, 1:4]), initial=0)
    assert max(alias, still) < 1e-9
    np.testing.assert_allclose(
        [alias, still], [row["alias"], row["unmoved"]], atol=1e-10
    )
    observed = hands[:width][mask][take]

    def logs(v):
        p = v[take, :4]
        return np.where(observed[:, None] > 0, np.log(p), np.log1p(-p))

    ll = logs(values)
    ratios = (ll[:, :1] - ll[:, 1:]).sum(axis=0)
    p = values[take, 0]
    mean = -(p * np.log(p) + (1 - p) * np.log1p(-p)).sum()
    sd = np.linalg.norm(np.sqrt(p * (1 - p)) * (np.log(p) - np.log1p(-p)))
    loss = -ll[:, 0].sum()
    np.testing.assert_allclose([loss, mean, sd], [row["loss"], row["mean"], row["sd"]])
    if sd:
        np.testing.assert_allclose((loss - mean) / sd, row["standardized"], atol=1e-8)
    else:
        assert row["standardized"] is None
    for j, key in enumerate(("matched", "constrained", "arbitrary"), 1):
        q = values[take, j]
        expected = (p * np.log(p / q) + (1 - p) * np.log((1 - p) / (1 - q))).sum()
        assert row[key]["separated"] == np.count_nonzero(abs(p - q) > 1e-10)
        np.testing.assert_allclose(
            [ratios[j - 1], expected],
            [row[key]["advantage"], row[key]["expected"]],
            atol=1e-8,
        )
    for (other, active, travelling), check in zip(
        controls, row["controls"], strict=True
    ):
        np.testing.assert_array_equal(active, mask)
        np.testing.assert_array_equal(travelling, moved)
        alt = logs(other)
        scores = (alt[:, :1] - alt[:, 1:]).sum(axis=0)
        np.testing.assert_allclose(scores, check["ratios"], atol=1e-8)
        np.testing.assert_allclose(
            np.max(abs(scores - ratios)), check["max_log_change"], atol=1e-8
        )
        np.testing.assert_allclose(
            np.max(abs(values[:, :4] - other[:, :4]), initial=0),
            check["max_error"],
            atol=1e-10,
        )


def audit(root):
    report = json.loads((HERE / "replicate.json").read_bytes())
    info, tape, hands = inbox(root, report)
    audit_sign.topology(info["faces"], report["degrees"])
    coexistence(tape["rate"], report["mixed"])
    hand(info, tape, hands, report["hand"])
    reading = report["field"]
    assert reading["writes"] == info["passes"]
    np.testing.assert_allclose(reading["limit"], np.sqrt(2 * np.log(3000)))
    test_compact.compare([test_compact.contrasts(info, tape)], reading["phase"])
    audit_l3.audit_gains(info, tape, reading["sources"])
    print("Matched repeat at receiver 1279", report["manifest"])


if __name__ == "__main__":
    audit(Path(sys.argv[1]))
