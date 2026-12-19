"""Check the coarse response from high receivers using face cooccurrence and explicit covariance."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh
from scipy.special import gammaincc

from . import audit_l3, audit_repeat

HERE = Path(__file__).parent
V = 97 / 300


def check(info, tape, row):
    faces = np.asarray(info["faces"])
    x = np.zeros((len(faces), 642))
    x[np.arange(len(faces))[:, None], faces] = 1
    m = x.sum(0)
    # An adjacent corner pair belongs to exactly two faces.
    L = (3 * np.diag(m) - x.T @ x) / 2
    spectrum, U = eigh(L, subset_by_index=(0, 36))
    np.testing.assert_allclose(row["spectrum"], spectrum, atol=1e-12)
    np.testing.assert_allclose(U[:, 1:].sum(0), 0, atol=1e-10)
    y = (4 * tape["rate"][:, :, 0] + 9 * tape["rate"][:, :, 2]) / 30
    d = U[:, 1:4]
    B = np.einsum("ij,ik->ijk", d, d)
    B -= np.eye(3)[None, :, :] * (d * d).sum(1)[:, None, None] / 3
    B = B.reshape(642, 9) / m[:, None]
    assert np.linalg.matrix_rank(B) == 5
    A = np.linalg.pinv(V * (B.T @ B), rcond=1e-10)
    measurement = y @ B
    total = np.sum((measurement @ A) * measurement)
    np.testing.assert_allclose(row["scalar"], total)
    np.testing.assert_allclose(
        row["tail"], gammaincc(2.5 * len(y), total / 2), atol=1e-20
    )
    windows = [(0, len(y))] + [
        (len(y) * i // 4, len(y) * (i + 1) // 4) for i in range(4)
    ]
    for (a, b), p in zip(windows, row["rows"], strict=True):
        assert p["first"] == a + 1 and p["last"] == b
        sums = measurement[a:b].sum(0)
        statistic = sums @ A @ sums / (b - a)
        np.testing.assert_allclose(statistic, p["scalar"])
        np.testing.assert_allclose(gammaincc(2.5, statistic / 2), p["tail"], atol=1e-20)
        for rank, band in zip((3, 8, 15, 24, 35), p["bands"], strict=True):
            assert rank == band["rank"]
            assert spectrum[rank + 1] - spectrum[rank] > 1e-7
            W = U[:, 1 : rank + 1] / np.sqrt(m)[:, None]
            gram = (W @ W.T) ** 2
            proxy = ((W**2).sum(1) * m).max() / 25
            assert gram.sum(1).max() <= proxy + 1e-11
            width = np.sqrt(V / (b - a)) * (
                np.sqrt(np.trace(gram)) + np.sqrt(2 * proxy * np.log(6200))
            )
            low, high = np.linalg.eigvalsh((W.T * y[a:b].sum(0)) @ W)[[0, -1]] / (b - a)
            np.testing.assert_allclose(
                [low, high, width, low - width, high + width],
                [band[t] for t in ("smallest", "largest", "error", "lower", "upper")],
                atol=1e-12,
            )


def audit(first, second):
    report = json.loads((HERE / "smooth.json").read_bytes())
    assert report["alpha"] == 0.01 / 62
    for key, f in [
        ("plan", HERE / "SMOOTH_PLAN.md"),
        ("long_digest", first / "manifest.json"),
        ("short_digest", second / "manifest.json"),
    ]:
        assert report[key] == sha256(f.read_bytes()).hexdigest()
    check(*audit_l3.delivered(first)[:2], report["long"])
    rep = json.loads((HERE / "replicate.json").read_bytes())
    check(*audit_repeat.inbox(second, rep)[:2], report["short"])
    print("Both receiver 1279 deliveries agree on all 62 comparisons")


if __name__ == "__main__":
    audit(*map(Path, sys.argv[1:]))
