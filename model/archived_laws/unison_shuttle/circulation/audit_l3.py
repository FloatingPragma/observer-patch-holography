"""Reopen the last receiver. Refit the current by independent high-end words and time innovations."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import norm

from .. import records
from . import hand, larger, test_compact, test_growth, test_slope

HERE = larger.HERE


def delivered(root):
    key = larger.KEY
    m = root / "manifest.json"
    if m.read_bytes() != (HERE / "level3" / "manifest.json").read_bytes():
        raise ValueError("wrong L3 run")
    receipt = root / "receipts.json"
    if receipt.read_bytes() != (HERE / "level3" / "receipts.json").read_bytes():
        raise ValueError("wrong L3 seals")
    manifest = json.loads(m.read_bytes())
    for k, name in (
        ("plan", HERE.parent / "PLAN.md"),
        ("joint_plan", HERE / "L3_PLAN.md"),
    ):
        assert manifest[k] == records.booking.digest(name)
    pin = manifest["cases"][key]
    folder = root / key
    for name, digest in pin["files"].items():
        assert records.booking.digest(folder / name) == digest
    log = json.loads((folder / "home.json").read_bytes())
    for seed in (717001, 717002):
        raw = np.random.default_rng(seed).integers(7, size=1280)
        if seed == 717001:
            assert (raw == 0).sum() != (raw == 6).sum()
        else:
            np.testing.assert_array_equal(
                log["initial_loads"], np.select([raw == 0, raw == 6], [0, 2], 1)
            )
    with np.load(folder / "pass.npz") as t, np.load(folder / "versions.npz") as b:
        info, tape, hands, seal = records.deliver(log, dict(t), dict(b), 1279)
    assert seal == json.loads(receipt.read_bytes())[key][1]
    assert "seed" not in info and info["strict_repairs"] == 191
    return info, tape, hands


def audit_gains(info, tape, report):
    _, degree, incident, sign, _, lo, hi = test_growth.oriented(info)
    B = incident * (2 * sign / degree)
    f, old, other, _ = test_growth.transfers(info, tape, lo, hi)
    sums = old[1:] + other[1:]
    eig, V = np.linalg.eigh(B.T @ B)
    assert abs(eig[0]) < 1e-10 and eig[1] > 1e-8
    eig = eig[1:]
    U = (B @ V[:, 1:]) / np.sqrt(eig)
    y = (tape["lo"][1:] + tape["hi"][1:]) / 2
    y = np.vstack((y, tape["close"][-1]))
    z = tape["rate"][1:] @ np.array([0, 0.4, 0, -0.6])
    # The time covariance at each positive eigenvalue is tridiagonal.
    innovations = np.empty((len(f) - 1, len(eig), 5))
    innovations[:, :, 0] = np.diff(y @ U, axis=0) + z @ (B.T @ U)
    innovations[:, :, 1] = f[:-1] @ U
    counts = []
    for idx, a in enumerate((3, 1, 2), 2):
        source = f[1:] * (sums == a)
        counts.append(int(np.count_nonzero(source)))
        innovations[:, :, idx] = source @ U
    np.testing.assert_array_equal(report["counts"], counts)
    diagonal = 6 + (39 / 25) * eig
    for i in range(len(innovations)):
        if i == 0:
            root = np.sqrt(diagonal)
        else:
            link = 3 / root
            innovations[i] += link[:, None] * innovations[i - 1]
            root = np.sqrt(diagonal - link * link)
        innovations[i] /= root[:, None]
    data = innovations.reshape(-1, 5)

    def check(y, X, names):
        R = np.linalg.qr(X, mode="r")
        se = np.linalg.norm(np.linalg.inv(R), axis=1)
        beta = np.linalg.solve(R, np.linalg.solve(R.T, X.T @ y))
        for name, x, err in zip(names, beta, se, strict=True):
            row = report[name]
            np.testing.assert_allclose([x, err], [row["value"], row["se"]], atol=1e-9)
            np.testing.assert_allclose(
                row["interval"],
                x + np.array([-1, 1]) * norm.isf(0.01 / 30) * err,
                atol=1e-9,
            )

    total = data[:, 2:].sum(1)
    check(data[:, 0], data[:, 2:], ["plus", "minus", "loss"])
    check(data[:, 0], total[:, None], ["total"])
    check(data[:, 0] - total, (data[:, 1] - total)[:, None], ["lag"])


def audit(root):
    report = json.loads((HERE / "joint.json").read_bytes())
    manifest = records.booking.digest(root / "manifest.json")
    assert report["manifest"] == manifest
    info, tape, hands = delivered(root)
    result = report["reading"]
    assert info["passes"] == result["writes"]
    test_compact.compare([test_compact.contrasts(info, tape)], result["phase"])
    np.testing.assert_allclose(result["limit"], np.sqrt(2 * np.log(3000)))
    audit_gains(info, tape, result["sources"])
    slopes = json.loads((HERE / "slope.json").read_bytes())["cases"][larger.KEY]
    test_slope.check_limits(tape["rate"], slopes)
    other = hand.examine(info, tape, hands)
    expected = json.loads((HERE / "hand.json").read_bytes())
    assert expected["manifest"] == manifest
    for key in ("signs", "moved", "prefix"):
        assert other[key] == expected["reading"][key]
    for k in hand.read.NAMES:
        np.testing.assert_allclose(
            other[k]["advantage"], expected["reading"][k]["advantage"], atol=1e-7
        )
    print("Matched receiver 1279", manifest)


if __name__ == "__main__":
    audit(Path(sys.argv[1]))
