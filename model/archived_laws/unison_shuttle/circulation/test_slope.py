"""Check the real-quadrature bounds at receivers 79 and 319."""

import json

import numpy as np
from scipy.linalg import helmert
from scipy.special import gammaincc
from scipy.stats import chi2, ncx2, norm

from . import slope
from .test_compact import HERE, PIN, REPEAT, REST_PIN, ROOT, inboxes

ALPHA = 0.01 / 210
V = 97 / 300


def check_profile(k, row):
    # Orthogonal contrasts delete the constant row and column exactly once.
    t, m = k.shape
    x = helmert(t) @ k @ helmert(m).T
    if t > m:
        x = x.T
    a, b = x.shape
    residual = np.cumsum(np.linalg.eigvalsh(x @ x.T / V))[::-1]
    # Under rank <= r, removal of a fixed r-plane containing the true
    # column space leaves (a-r)*b pure noise coordinates. Best fit costs less.
    df = b * np.arange(a, 0, -1)
    rejected = residual > chi2.isf(0.01 / 42, df)
    r = next((i for i in range(a) if not rejected[i]), a)
    assert row["lower"] == r
    np.testing.assert_array_equal(row["df"], df[: r + 1])
    np.testing.assert_allclose(row["chi2"], residual[: r + 1], rtol=1e-10)
    np.testing.assert_allclose(
        [row["additive"], row["single_product"]],
        gammaincc(df[:2] / 2, residual[:2] / 2),
        atol=1e-14,
    )


def check_limits(rate, row):
    a, b, c, d = rate.transpose(2, 0, 1)
    k = (4 * a + 9 * c) / 30
    n = k.size
    assert k.shape == (row["writes"], row["corners"])
    lo, hi = row["mean"]
    z = np.array([k.mean() - lo, hi - k.mean()]) * np.sqrt(n / V)
    square = row["second_lower"]
    # Forward probabilities at the archived endpoints, not another root fit.
    tails = list(norm.sf(z))
    tails.append(ncx2.sf(np.sum(k**2) / V, n, n * square / V))
    for y, label in ((a + 1j * b, "triplet_upper"), (c + 1j * d, "doublet_upper")):
        tails.append(ncx2.cdf(np.sum(abs(y) ** 2) / 3, 2 * n, n * row[label] / 3))
    np.testing.assert_allclose(tails, ALPHA, rtol=1e-7)
    # On [-1,1], k^2 +/- k <= 2 times the corresponding sign indicator.
    negative = max(0.0, (square - hi) / 2)
    np.testing.assert_allclose(row["negative_fraction"], negative)
    assert (negative * k.shape[1] > 1) == row["same_write_negative"]
    positive = (square + lo) / 2
    np.testing.assert_allclose(positive, row["positive_fraction"])
    assert positive * k.shape[1] > 1 and row["same_write_positive"]
    check_profile(k, row["profile"])


def audit(report):
    assert report["alpha"] == ALPHA
    keys = set()
    for root, pin, receiver in (
        (ROOT, PIN, 79),
        (HERE.parent / "repeat" / "sample", REPEAT, 319),
        (HERE.parent / "rest" / "sample", REST_PIN, 79),
    ):
        for key, _, tape in inboxes(root, pin, receiver):
            check_limits(tape["rate"], report["cases"][key])
            keys.add(key)
    assert len(keys) == 41
    assert keys == {
        k for k in report["cases"] if k.startswith(("shuttle/L1-", "shuttle/L2-"))
    }


def test_slope():
    audit(json.loads((HERE / "slope.json").read_bytes()))


def test_sign_and_interaction_control():
    # Algebraic detector control only. Alternate identity and the scalar
    # blocks exp(2 pi i/3) I_3, -I_2. Their ideal slopes are 1 and -4/5.
    mask = np.indices((64, 64)).sum(0) % 2
    rate = np.where(mask[..., None], [-1.5, 1.5 * np.sqrt(3), -2, 0], [3, 0, 2, 0])
    row = slope.estimate(rate)
    assert row["same_write_negative"] and row["same_write_positive"]
    assert row["profile"]["lower"] == 1
    # Confine variation to a corner effect and a write effect.
    assert slope.profile(mask[:1] + mask[:, :1], V)["lower"] == 0
