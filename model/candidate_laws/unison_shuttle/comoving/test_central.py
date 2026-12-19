"""Audit paired-cut power by fitting the full stack of observations in each cycle mode."""

import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from ...chime import sphere
from ...unison_loom import balance, reader
from ..fringe import journal

HERE = Path(__file__).parent


def contacts(info, tape):
    D = balance.design(info)[0]
    low, high = D.argmax(0), D.argmin(0)
    words = sphere._codes(info).reshape(80, -1, 3).astype(int)
    k = (tape["lab"][:, high] == low[:, None]).argmax(2)
    right = words[high, np.arange(len(k))[:, None], k]
    f = right // 27 - right // 3 % 3
    q = (words[:, :, -1] // 3 % 3).T - np.array(info["initial_loads"])
    np.testing.assert_array_equal(f.cumsum(0) @ D.T, q)
    return D, f, q


def batch(info, tape, i, j):
    D, f, q = contacts(info, tape)
    T = len(f)
    assert 1 <= i < j <= T
    idx = np.array([i - 1, j - 1])
    sign = np.array([-1, 1])
    # The minimum-norm flux with given divergence is the gradient component.
    grad = np.linalg.lstsq(D, q[idx].T, rcond=None)[0]
    gradient = np.sum(grad**2, axis=0) @ sign / 12
    C = balance.loops(info, D)
    B = 2 * C / np.sum(abs(C), axis=0)
    U, s, _ = np.linalg.svd(B, full_matrices=False)
    assert np.count_nonzero(s > 1e-8) == 41
    U, s = U[:, :41], s[:41]
    np.testing.assert_allclose(D @ U, 0, atol=1e-12)
    opening = (tape["lo"][1:] + tape["hi"][1:]) / 2
    loops = tape["rate"][1:] @ np.array([0, 0.4, 0, -0.6])
    observations = np.vstack([opening, tape["close"][-1], f[1:] - loops @ B.T]) @ U
    # Unknown mode mean at each cut. Observations are absolute levels or
    # consecutive differences. No shared first-loop noise from paired starts.
    H = np.vstack((np.eye(T), np.diff(np.eye(T), axis=0)))
    R = np.empty((41, 2 * T - 1))
    R[:, :T] = 3
    R[:, T:] = (39 / 25) * s[:, None] ** 2
    rhs = H.T / R[:, None, :]
    target = np.broadcast_to(np.eye(T)[idx], (41, 2, T))
    coeff = np.linalg.solve(rhs @ H, target.transpose(0, 2, 1)).transpose(0, 2, 1) @ rhs
    np.testing.assert_allclose(coeff @ H, target, atol=1e-12)
    cov = (coeff * R[:, None, :]) @ coeff.transpose(0, 2, 1)
    assert np.all(cov[:, 0, 1] > -1e-15)
    x = (coeff @ observations.T[:, :, None])[..., 0]
    L = np.linalg.cholesky(cov)
    A = L.transpose(0, 2, 1) @ (sign[:, None] * L)
    eigen = np.linalg.eigvalsh(A)
    assert np.all(eigen[:, 0] < 0) and np.all(eigen[:, 1] > 0)
    noise = eigen.sum()
    square = np.sum(sign * x**2)
    return dict(
        gradient=gradient,
        noise=noise,
        square=square,
        proxy=np.sum(((x * sign)[:, None, :] @ L) ** 2),
        trace=np.sum(eigen**2),
        fourth=np.sum(eigen**4),
        norm=np.max(abs(eigen)),
        estimate=gradient + (square - noise) / 12,
    )


def live(info, tape, i, j):
    from . import read

    _, f, _ = contacts(info, tape)
    # An interior close can change later repairs. The first opening and loop
    # belong to both arms of a start. Poison all these channels in the audit.
    safe = {k: v.copy() for k, v in tape.items()}
    for k in ("lo", "hi", "rate"):
        safe[k][0] = np.nan
    safe["close"][:-1] = np.nan
    return read.central(reader.layout(info), f, safe, i, j)


def check(actual, expected):
    for key, value in expected.items():
        np.testing.assert_allclose(
            actual[key], value, atol=1e-10, rtol=1e-10, err_msg=key
        )


def test_adjacent_cuts():
    _, info, tape, _ = next(journal.cases())
    t = info["passes"]
    for i, j in ((1, 2), (t - 1, t), (1, t)):
        check(live(info, tape, i, j), batch(info, tape, i, j))


def pooled(rows):
    def total(k):
        return sum(row[k] for row in rows)

    norm = max(r["norm"] for r in rows)
    x = total("proxy")
    trace = total("trace")
    fourth = total("fourth")
    t = np.log(1000)

    # Invert the auxiliary lower tail numerically on the increasing branch.
    def low(r):
        return r + trace - np.sqrt((4 * fourth + 8 * norm**2 * r) * t) - x

    upper = brentq(low, 0, 10 * (x + trace))
    radius = (np.sqrt((4 * trace + 8 * upper) * t) + 2 * norm * t) / (12 * len(rows))
    estimate = total("estimate") / len(rows)
    return estimate, radius, upper


def test_selected_power():
    result = json.loads((HERE / "result.json").read_bytes())
    rows = []
    for key, info, tape, _ in journal.cases():
        row = result["cases"][key]
        _, f, q = contacts(info, tape)
        loads = q + np.array(info["initial_loads"])
        pairs = (loads == 0).sum(axis=1)
        np.testing.assert_array_equal(pairs, (loads == 2).sum(axis=1))
        eligible = [
            (i, j)
            for i in range(1, min(22, len(f)))
            for j in range(i + 1, min(22, len(f)) + 1)
            if pairs[i - 1] == pairs[j - 1] > 0 and f[i:j].any()
        ]
        if not eligible:
            assert row is None
            continue
        i, j = row["i"], row["j"]
        assert (i, j) in eligible and pairs[i - 1] == row["pairs"]
        assert row["moves"] == np.count_nonzero(f[i:j])
        expected = batch(info, tape, i, j)
        check(row["central"], expected)
        check(live(info, tape, i, j), expected)
        rows.append(expected)
    assert len(rows) == result["pooled"]["eligible"]
    estimate, radius, upper = pooled(rows)
    check(
        result["pooled"]["central"],
        dict(
            estimate=estimate,
            error=radius,
            proxy_upper=upper,
            lower=estimate - radius,
            gradient=np.mean([r["gradient"] for r in rows]),
        ),
    )
