"""Receiver 1279 audit of held angular forecasts, replayed in past-first order."""

from functools import lru_cache
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh, solve_toeplitz
from scipy.optimize import bisect
from scipy.special import jv, jvp, ndtri

from ..circulation import audit_l3, audit_repeat, test_growth
from ...chime import sphere

HERE = Path(__file__).parent


def survey(info, tape):
    # The raw angular basis can rotate within each multiplet. All forecast
    # filters are scalar within each such group, so gains must agree.
    _, m, C, sign, _, low, high = test_growth.oriented(info)
    C = C.astype(float)
    eig, u = eigh(C.T @ C, subset_by_index=(1, 16))
    for i, j in ((0, 3), (3, 8), (8, 11), (11, 15)):
        assert np.ptp(eig[i:j]) < 1e-10 and eig[j] - eig[j - 1] > 1e-7
    p = C @ u[:, :15] / np.sqrt(eig[:15])
    loop = -(C.T @ p) * (2 * sign / m)[:, None]
    cov = loop.T @ loop * 39 / 25
    sd = np.sqrt(np.diag(cov))
    np.testing.assert_allclose(cov, np.diag(sd**2), atol=1e-12)
    for band in np.split(sd, [3, 8, 11]):
        assert np.ptp(band) < 1e-11
    raw = tape["rate"]
    h = ((2 * raw[..., 1] - 3 * raw[..., 3]) / 5) @ loop
    y = (tape["lo"] @ p + tape["hi"] @ p) / 2
    codes = sphere._codes(info).reshape(1280, len(h), 3)
    j = np.empty_like(h)
    for i, labels in enumerate(tape["lab"]):
        yes = labels[high] == low[:, None]
        assert np.all(yes.sum(1) == 1)
        a = codes[high, i, yes.argmax(1)].astype(int)
        j[i] = (a // 27 - a // 3 % 3) @ p
    return h / sd, y, j, sd


@lru_cache(None)
def roots(ell):
    # d[x^(-1/2) J_(ell+1/2)(x)]/dx, dropping a positive factor.
    def f(x):
        return 2 * x * jvp(ell + 0.5, x) - jv(ell + 0.5, x)

    grid = np.linspace(0.05, 40, 605)
    idx = np.where(np.diff(np.sign(f(grid))) != 0)[0]
    alpha = np.array([bisect(f, grid[i], grid[i + 1], xtol=1e-14) for i in idx[:8]])
    assert len(alpha) == 8 and alpha[0] ** 2 > ell * (ell + 1)
    return alpha


@lru_cache(None)
def weights(name, ell, params, horizon):
    q, speed, decay, amplitude = params
    if name == "fixed":
        ell = 1
    if name in ("exponential", "surface"):
        alpha = np.array([np.sqrt(ell * (ell + 1))])
        mass = np.ones(1)
    else:
        alpha = roots(ell)
        mass = alpha ** (2 - q) / (alpha**2 - ell * (ell + 1))
    lag = np.arange(16 + horizon)
    signal = (
        amplitude
        * np.exp(-decay * lag)
        * (np.cos(np.outer(lag, speed * alpha)) @ mass)
        / mass.sum()
    )
    autocov = signal[:16].copy()
    autocov[0] += 1
    target = np.convolve(signal[1:], np.ones(horizon), mode="valid")
    return solve_toeplitz(autocov, target)


def train(prefix, fits):
    assert prefix.shape == (128, 8)
    out = {}
    for horizon in (1, 8):
        windows = np.lib.stride_tricks.sliding_window_view(prefix, 16 + horizon, axis=0)
        x, y = windows[..., 15::-1], windows[..., 16:].sum(2)
        design = x.reshape(-1, 16)
        augmented = np.vstack((design, np.sqrt(len(design)) * np.eye(16)))
        out["ridge", horizon] = np.linalg.lstsq(
            augmented, np.r_[y.ravel(), np.zeros(16)], rcond=None
        )[0]
        out["zero", horizon] = np.zeros(16)
        if horizon != 1:
            continue
        for name in ("ball", "surface", "fixed", "exponential"):
            q = (0, 2) if name in ("ball", "fixed") else (0,)
            speeds = np.arange(1, 25) / 200
            if name == "surface":
                speeds = np.r_[speeds, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8]
            if name == "exponential":
                speeds = (0,)

            def error(params):
                left = x[:, :3] @ weights(name, 1, params, 1)
                right = x[:, 3:] @ weights(name, 2, params, 1)
                return np.sum((np.column_stack((left, right)) - y) ** 2)

            options = product(q, speeds, (0, 0.03, 0.1, 0.3), (0.03, 0.1, 0.3, 1, 3))
            chosen = min(options, key=error)
            row = fits[name]
            np.testing.assert_allclose(
                chosen, [row[k] for k in ("q", "c", "gamma", "A")]
            )
            np.testing.assert_allclose(error(chosen), row["loss"], rtol=1e-9)
            for h in (1, 8):
                out[name, h] = weights(name, 3, chosen, h)
    return out


def panel(h, y, j, sd, filters, row):
    horizon = row["h"]
    starts = np.arange(128, len(h) - horizon, horizon)
    assert row["blocks"] == len(starts)
    assert row["last"] == starts[-1] + horizon
    # Issue each prediction from readings strictly before the target.
    sub = {name: b for (name, n), b in filters.items() if n == horizon}
    assert row["rules"].keys() == sub.keys()
    for name, b in sub.items():
        np.testing.assert_allclose(b[::-1], row["rules"][name], atol=1e-11)
    predictions = {name: [] for name in sub}
    for t in starts:
        past = h[t - 16 : t, 8:][::-1]
        for name, b in sub.items():
            predictions[name].append(b @ past)
    held = np.arange(128, starts[-1] + horizon)
    kick = h[held, 8:].reshape(len(starts), horizon, 7).sum(1)
    net = np.diff(y[:, 8:], axis=0) - j[:-1, 8:]
    electric = net[held].reshape(len(starts), horizon, 7).sum(1) / sd[8:]
    pairs = {("ball", k) for k in sub if k != "ball"} | {
        (k, "zero") for k in sub if k not in ("ball", "zero")
    }
    for trial in row["comparisons"]:
        first, second = trial["first"], trial["second"]
        pairs.remove((first, second))
        p, q = (np.asarray(predictions[k]) for k in (first, second))
        delta = p - q
        # Predictable variance for the kick gain, conditional variance
        # on the electric endpoint errors after combining repeated uses.
        vm = 4 * horizon * np.sum(delta**2)
        g = delta / sd[8:]
        ve = 24 * (np.sum(g * g) - np.sum(g[:-1] * g[1:]))
        lam = np.exp2(-np.arange(21, dtype=float))
        magnetic = min((np.log(302400) + 0.5 * lam**2 * vm) / lam)
        electric_width = -ndtri(0.01 / 144) * np.sqrt(ve)
        for label, target, width in (
            ("magnetic", kick, magnetic),
            ("electric", electric, electric_width),
        ):
            gain = np.sum((2 * target - p - q) * delta)
            np.testing.assert_allclose(
                [gain, width],
                [trial[label]["gain"], trial[label]["width"]],
                rtol=1e-8,
                atol=1e-7,
            )
    assert not pairs


def check(info, tape, report):
    h, y, j, sd = survey(info, tape)
    filters = train(h[:128, :8], report["fits"])
    assert [p["h"] for p in report["panels"]] == [1, 8]
    for row in report["panels"]:
        panel(h, y, j, sd, filters, row)


def audit(first, second):
    report = json.loads((HERE / "radial.json").read_bytes())
    assert report["alpha"] == 0.01 / 72
    assert report["plan"] == sha256((HERE / "RADIAL_PLAN.md").read_bytes()).hexdigest()
    for key, root in (("long", first), ("short", second)):
        assert (
            report[key + "_digest"]
            == sha256((root / "manifest.json").read_bytes()).hexdigest()
        )
    check(*audit_l3.delivered(first)[:2], report["long"])
    rep = json.loads((audit_repeat.HERE / "replicate.json").read_bytes())
    check(*audit_repeat.inbox(second, rep)[:2], report["short"])
    print("Receiver 1279 matched both prefixes and all 72 angular loss comparisons")


if __name__ == "__main__":
    audit(*map(Path, sys.argv[1:]))
