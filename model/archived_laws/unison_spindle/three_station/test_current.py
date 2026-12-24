"""Check current from endpoint readings in independent flux coordinates."""

import json
from pathlib import Path
import sys
import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu
from . import current, routes

HERE = current.HERE
CASES = json.loads((HERE / "current.json").read_bytes())["cases"]


def direct(info, row, tape=None):
    code = routes.rec.sphere._codes(info).astype(int)
    a, b, c, d = (code // j % 3 for j in (27, 9, 3, 1))
    assert ((a != 1) & (b == 1) & (a != c)).sum() == row["moves"]
    assert ((a == 0) & (b == 2) & (c == 1) & (d == 1)).sum() == row["annihilations"]
    assert row["initial"] - 2 * row["annihilations"] == row["survivors"]
    held = c[:, 2::3] - 1
    assert np.all(held.sum(0) == held.sum(0)[0])
    assert (held[:, -1] != 0).sum() == row["survivors"]
    if tape is None:
        return
    lo, hi = routes.rec.reader.layout(info).pair.T
    arr = np.arange(len(lo))
    B = csc_matrix(
        (np.r_[np.ones(len(lo)), -np.ones(len(lo))], (np.r_[lo, hi], np.r_[arr, arr]))
    )
    reading = B @ tape["close"].T
    expected = held - (a[:, :1] - 1)
    w = held - held.mean(1, keepdims=True)
    z = np.abs(w).sum()
    value = (w * reading).sum() / z
    err = np.sqrt(3) * np.linalg.norm(B.T @ w) / z
    pred = (w * expected).sum() / z
    data = row["transfer"]
    np.testing.assert_allclose(
        [value, err, pred, value - 5 * err],
        [data["dynamic"][k] for k in ("measured", "sigma", "prediction", "lower")],
        atol=1e-10,
    )
    later = B @ ((tape["lo"][1:] + tape["hi"][1:]) / 2).T
    short = expected[:, :-1]
    u = short - short.mean(1, keepdims=True)
    scale = abs(u).sum()
    alternative = row["next_opening"]["dynamic"]
    np.testing.assert_allclose(
        [
            (u * later).sum() / scale,
            (u * short).sum() / scale,
            np.sqrt(3) * np.linalg.norm(B.T @ u) / scale,
        ],
        [alternative[k] for k in ("measured", "prediction", "sigma")],
        atol=1e-10,
    )
    J = B[1:]
    chol = splu((J @ J.T).tocsc())

    def cost(resid):
        p = J.T @ chol.solve(resid[1:])
        return (p**2).sum() / 3

    R = cost(reading - expected)
    late = expected.copy()
    late[:, 1:] = expected[:, :-1]
    late[:, 0] = 0
    np.testing.assert_allclose(
        [R, (cost(reading) - R) / 2, (cost(reading - late) - R) / 2],
        [data[k] for k in ("residual", "vs_none", "vs_delayed")],
        rtol=1e-9,
    )


def test_cases():
    baseline = json.loads((HERE / "settlements/000/home.json").read_bytes())
    direct(baseline, CASES["L3-1804"])
    for row in CASES.values():
        assert row["min_chord"] > 0.069
        assert row["total_variation"][2] < 0.008
        assert row["peak"][2] < 0.048
        r = row["transfer"]
        assert r["dynamic"]["lower"] > 0.42
        assert abs(r["gain"] - 1) < r["error"]
        assert 0.01 < r["tail"] < 0.99
        assert r["vs_delayed"] > 500


def test_sphere():
    info, tape, signs, _ = routes.rec.booking.receive(HERE.parent / "records/L2-6093")
    direct(info, current.traverse(info, tape, signs), tape)


if __name__ == "__main__":
    for key, row in CASES.items():
        info, tape, _, seals = routes.larger.read(Path(sys.argv[1]), "spindle", key)
        assert seals == row["receipts"]
        direct(info, row, tape)
        print(key, "OK", flush=True)
