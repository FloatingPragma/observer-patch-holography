"""Verify both held endpoints from last receiver deliveries and modal Green functions."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh
from scipy.stats import chi2, norm

from ...chime import sphere
from ..circulation import audit_l3, audit_repeat

HERE = Path(__file__).parent


def survey(info, tape):
    # Each native seam joins two oppositely oriented triangle sides. The
    # lexicographically first pair of homes at a corner opens its native ring.
    sides = {}
    for home, (a, b, c) in enumerate(info["faces"]):
        for x, y in ((a, b), (b, c), (c, a)):
            sides.setdefault(tuple(sorted((x, y))), []).append((home, x, y))
    pairs, corners = [], []
    for edge in sorted(sides):
        (i, x, y), (j, end, start) = sides[edge]
        assert i < j and (x, y) == (start, end)
        pairs.append((i, j))
        corners.append((x, y))
    s = np.zeros(642)
    for e in sorted(range(len(pairs)), key=pairs.__getitem__):
        x, y = corners[e]
        if not s[x]:
            s[x] = 1
        if not s[y]:
            s[y] = -1
    x, y = np.array(corners).T
    assert len(x) == 1920 and np.all(abs(s) == 1)
    degree = np.bincount(np.r_[x, y]).astype(float)
    lap = np.diag(degree)
    lap[x, y] = lap[y, x] = -1
    eig, basis = eigh(lap, subset_by_index=(0, 16))
    assert all(eig[r + 1] > eig[r] + 1e-7 for r in (0, 3, 8, 15))
    lam = eig[1:16]
    u = basis[:, 1:16]
    p = (u[x] - u[y]) / np.sqrt(lam)
    np.testing.assert_allclose(p.T @ p, np.eye(15), atol=1e-11)

    # The higher endpoint writes the opposite of the lower endpoint's gain.
    T = info["passes"]
    low, high = np.array(pairs).T
    code = sphere._codes(info).reshape(len(info["faces"]), T, 3)
    j = np.empty((T, 15))
    for t, slots in enumerate(tape["lab"]):
        slot = slots[high] == low[:, None]
        assert np.all(slot.sum(1) == 1)
        word = code[high, t, slot.argmax(1)].astype(int)
        j[t] = (word // 27 - word // 3 % 3) @ p
    a, b, c, d = tape["rate"].transpose(2, 0, 1)
    force = (-2 * s / degree)[:, None] * u * np.sqrt(lam)
    cov = 39 / 25 * force.T @ force
    h = ((2 * b - 3 * d) / 5) @ force
    opening = (tape["lo"] @ p + tape["hi"] @ p) / 2
    close = tape["close"] @ p
    # Project each real quadrature before the trailing 32-label average.
    g = u * np.sqrt(lam * 2 / 3) / np.sqrt(degree[:, None])
    products = (g[:, :, None] * g[:, None, :]).reshape(642, -1)
    instant = ((4 * a + 9 * c) / 30) @ products
    means = np.lib.stride_tricks.sliding_window_view(instant, 32, axis=0).mean(2)
    k = means.reshape(-1, 15, 15)
    return lam, cov, k, opening[31:], h[31:], j[31:], close[31:-1]


def apply(m, x):
    return np.einsum("bij,bj->bi", m, x)


def multiplier(row, cov, k, opening, h, j, close):
    # Collect each meter's coefficient before squaring, including both uses
    # of an interior H. Recover the variance polynomial at 0 and +/-1.
    w = apply(k[:-1], close)
    v = apply(k[:-1], w)
    delta = np.diff(h, axis=0)
    mean = [(w * delta).sum(), (v * (opening[:-1] + j[:-1] + h[:-1])).sum()]

    def var(m):
        weights = np.zeros_like(h)
        weights[:-1] = m * v - w
        weights[1:] += w
        return np.sum((weights @ cov) * weights) + 3 * np.sum((m * v) ** 2)

    c, plus, minus = var(0), var(1), var(-1)
    variance = [c, (plus - minus) / 2, (plus + minus) / 2 - c]
    np.testing.assert_allclose(mean, row["mean"], atol=1e-9, rtol=1e-8)
    np.testing.assert_allclose(variance, row["variance"], atol=1e-9, rtol=1e-8)
    coefficients = np.polynomial.polynomial.polymul(mean, mean) - norm.isf(
        0.01 / 276
    ) ** 2 * np.array(variance)
    # Every observed acceptance set is a bounded, nondegenerate interval.
    roots = np.roots(coefficients[::-1])
    assert coefficients[-1] > 0 and np.isreal(roots).all()
    np.testing.assert_allclose([np.sort(roots)], row["intervals"], atol=1e-8)


def forecast(k, currents, observed):
    # In each eigenmode the 2x2 transfer has trace 2-k and determinant 1.
    # Cayley-Hamilton gives A^i = p_i A - p_{i-1} I. Each current enters
    # exactly like a shift in the starting electric reading for that step.
    n, horizon, r = currents.shape
    eig, modes = np.linalg.eigh(k)
    back = modes.transpose(0, 2, 1)
    x, h = np.split(observed, 2, axis=1)
    inputs = currents @ modes
    inputs[:, 0] += apply(back, x)
    prev, p = np.zeros_like(eig), np.ones_like(eig)
    ex, mag = np.zeros_like(eig), np.zeros_like(eig)
    for i in range(horizon - 1, -1, -1):
        ex += (p - prev) * inputs[:, i]
        mag -= eig * p * inputs[:, i]
        if i:
            prev, p = p, (2 - eig) * p - prev
    off = -eig * p
    diag = p - prev
    hh = apply(back, h)
    result = np.hstack(
        (apply(modes, ex + p * hh), apply(modes, mag + (diag + off) * hh))
    )

    def matrix(coeff):
        return (modes * coeff[:, None, :]) @ back

    a = matrix(diag)
    c = matrix(off)
    transition = np.empty((n, 2 * r, 2 * r))
    transition[:, :r, :r] = a
    transition[:, :r, r:] = matrix(p)
    transition[:, r:, :r] = c
    transition[:, r:, r:] = a + c
    return result, transition


def power(row, whitened):
    statistic = np.sum(whitened**2)
    assert row["df"] == whitened.size
    np.testing.assert_allclose(statistic, row["stat"], rtol=1e-8)
    np.testing.assert_allclose(
        chi2.sf(statistic, whitened.size), row["tail"], atol=1e-11
    )


def panel(row, lam, cov, k, opening, h, j, close):
    horizon = row["h"]
    first = np.arange(0, len(j) - horizon, horizon + 1)
    np.testing.assert_array_equal(row["starts"], first + 32)
    t = first[:, None] + np.arange(horizon)
    last = first + horizon
    n, r = len(first), len(lam)
    impulses = j[t]
    residual = opening[last] - opening[first] - (impulses + h[t]).sum(1)
    chol = np.linalg.cholesky(6 * np.eye(r) + horizon * cov)
    power(row["balance"], np.linalg.solve(chol, residual.T))

    # Auxiliary prediction starts after the first gain, with force zero.
    full = k[first]
    direction_inputs = impulses.copy()
    direction_inputs[:, 0] = close[first]
    auxiliary = forecast(full, direction_inputs, np.zeros((n, 2 * r)))[0]
    auxiliary[:, :r] -= direction_inputs.sum(1)
    start = np.hstack((opening[first], h[first]))
    end = np.hstack((opening[last], h[last]))
    R = np.eye(2 * r) * 3
    R[r:, r:] = cov
    scalar = np.mean(np.diagonal(full, axis1=1, axis2=2) / lam, axis=1)
    rules = dict(
        full=full,
        zero=0 * full,
        reverse=-full,
        scalar=scalar[:, None, None] * np.diag(lam),
        omit=full,
    )
    assert row["models"].keys() == rules.keys()
    for name, response in rules.items():
        model = row["models"][name]
        predicted, f = forecast(
            response, impulses if name != "omit" else impulses * 0, start
        )
        chol = np.linalg.cholesky(R + f @ R @ f.transpose(0, 2, 1))
        z = np.linalg.solve(chol, np.stack((end - predicted, auxiliary), axis=2))
        residual, weight = z.transpose(2, 0, 1)
        power(model, residual)
        precision = np.sum(weight**2)
        score = np.sum(weight * residual) / np.sqrt(precision)
        np.testing.assert_allclose(
            [precision, score], [model["precision"], model["z"]], atol=1e-8
        )


def check(info, tape, report):
    lam, cov, k, opening, h, j, close = survey(info, tape)
    for rank, row in zip((3, 8, 15), report, strict=True):
        assert row["rank"] == rank
        args = (
            cov[:rank, :rank],
            k[:, :rank, :rank],
            *(x[:, :rank] for x in (opening, h, j, close)),
        )
        multiplier(row["multiplier"], *args)
        assert [z["h"] for z in row["panels"]] == [1, 16]
        for z in row["panels"]:
            panel(z, lam[:rank], *args)


def audit(long_root, short_root):
    report = json.loads((HERE / "result.json").read_bytes())
    assert report["plan"] == sha256((HERE / "PLAN.md").read_bytes()).hexdigest()
    assert report["alpha"] == 0.01 / 138
    np.testing.assert_allclose(norm.sf(report["cutoff"]), 0.01 / 276)
    for key, root in (("long_digest", long_root), ("short_digest", short_root)):
        assert report[key] == sha256((root / "manifest.json").read_bytes()).hexdigest()
    check(*audit_l3.delivered(long_root)[:2], report["long"])
    repeat = json.loads((audit_repeat.HERE / "replicate.json").read_bytes())
    check(*audit_repeat.inbox(short_root, repeat)[:2], report["short"])
    print("Matched receiver 1279 on both propagation surveys")


if __name__ == "__main__":
    audit(*map(Path, sys.argv[1:]))
