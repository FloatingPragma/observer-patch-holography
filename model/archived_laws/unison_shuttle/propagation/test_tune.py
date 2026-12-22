"""Calibration controls and an optional raw receiver 1279 audit of all 24 tests."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ..circulation import audit_l3, audit_repeat
from . import audit, tune

HERE = Path(__file__).parent


def report():
    data = json.loads((HERE / "tune.json").read_bytes())
    assert data["plan"] == tune.plan() and data["alpha"] == 0.01 / 24
    return data


def test_intersections():
    # Check every root independently. On these histories every leading
    # coefficient is positive, so bounded intervals or empty sets suffice.
    data = report()
    for name in ("long", "short"):
        for row in data[name]:
            low, high = -np.inf, np.inf
            for test in row["tests"]:
                a, b, c = np.subtract(test["score"], test["bound"])
                assert c > 0
                centre = -b / (2 * c)
                radius2 = centre**2 - a / c
                if radius2 < 0:
                    assert not test["intervals"]
                    low, high = 1, 0
                else:
                    lo, hi = centre + np.array([-1, 1]) * np.sqrt(radius2)
                    np.testing.assert_allclose([[lo, hi]], test["intervals"], atol=1e-9)
                    low, high = max(low, lo), min(high, hi)
            assert low > high and not row["intervals"]
    assert tune.intersect([[None, -3], [5, None]], [[-4, 6]]) == [[-4, -3], [5, 6]]


def test_manufactured_controls():
    # Exact algebraic inputs only, with X measured by the NEXT opening.
    # Constant gain 2 works even if the matrix changes every step.
    t = np.arange(256)
    k = (1 + 0.2 * np.cos(t))[:, None, None]
    y = (20 + t % 5)[:, None]
    h = np.r_[0, np.cumsum(-2 * k[:, 0, 0] * y[:, 0])][:, None]
    for n in (1, 4, 16, 64):
        row = tune.test_block(n, h, y, k, np.eye(1))
        ((lo, hi),) = row["intervals"]
        assert 0 < lo < 2 < hi
        # With one reproducible gain per half but opposite signs, no
        # fixed real number can satisfy these same contrasts.
        broken = h.copy()
        broken[128:] = 2 * h[128] - broken[128:]
        assert not tune.test_block(n, broken, y, k, np.eye(1))["intervals"]


def verify(test, n, force, next_y, k, cov):
    # Integrate by parts: each force meter enters once with its net weight.
    theta = np.pi / (n + 1)
    w = np.sin(theta * np.arange(1, n + 1)) / np.sqrt((n + 1) * (1 - np.cos(theta)))
    diff = np.r_[0, w] - np.r_[w, 0]
    starts = np.arange(0, len(force) - n, n + 1)
    d = len(starts) * len(cov)
    assert (n, len(starts), d) == (test["size"], test["blocks"], test["df"])
    delta = np.einsum("j,bji->bi", diff, force[starts[:, None] + np.arange(n + 1)])
    projection = np.zeros_like(delta)
    scale = np.zeros((len(starts), *cov.shape))
    for i, wi in enumerate(w):
        t = starts + i
        g = wi * k[t]
        projection += (g @ next_y[t, :, None])[..., 0]
        scale += 3 * (g @ g.transpose(0, 2, 1))
    # Evaluate scores at three gains without whitening the data.
    for a in (-1, 0, 1):
        residual = delta + a * projection
        score = np.sum(residual.T * np.linalg.solve(cov, residual.T))
        np.testing.assert_allclose(score, np.polyval(test["score"][::-1], a), rtol=1e-8)
    # Symmetric inverse square root gives the same spectrum as Cholesky.
    eig, u = np.linalg.eigh(cov)
    root = (u / np.sqrt(eig)) @ u.T
    lam = np.linalg.eigvalsh(root @ scale @ root)
    np.testing.assert_allclose(
        [lam.sum(), np.linalg.norm(lam), lam.max()],
        [test["trace"], test["frobenius"], test["peak"]],
        rtol=1e-8,
    )
    x = np.log(2400)
    np.testing.assert_allclose(
        [
            d + 2 * np.sqrt(d * x) + 2 * x,
            0,
            lam.sum() + 2 * np.sqrt(x * np.sum(lam**2)) + 2 * x * lam.max(),
        ],
        test["bound"],
        rtol=1e-8,
    )


def check(info, tape, rows):
    _, cov, k, opening, h, _, _ = audit.survey(info, tape)
    for r, row in zip((3, 8, 15), rows, strict=True):
        assert r == row["rank"]
        for n, test in zip((1, 4, 16, 64), row["tests"], strict=True):
            verify(test, n, h[:, :r], opening[1:, :r], k[:-1, :r, :r], cov[:r, :r])


def repeat(first, second):
    data = report()
    for name, root in (("long", first), ("short", second)):
        assert (
            data[name + "_digest"]
            == sha256((root / "manifest.json").read_bytes()).hexdigest()
        )
    check(*audit_l3.delivered(first)[:2], data["long"])
    rep = json.loads((audit_repeat.HERE / "replicate.json").read_bytes())
    check(*audit_repeat.inbox(second, rep)[:2], data["short"])
    test_intersections()
    print("Receiver 1279 matched all 24 scalar comparisons")


if __name__ == "__main__":
    repeat(*map(Path, sys.argv[1:]))
