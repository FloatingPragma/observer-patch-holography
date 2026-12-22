"""Conditional bounds for a growing chart from one sealed inbox at a time."""

import json
from pathlib import Path

import numpy as np
from scipy.stats import chi2, norm

from .. import records
from ..balance import work
from ..cycles import prices
from ..rest import current, distance, one
from . import read

HERE = Path(__file__).parent
ALPHA = 0.01 / (6 * (33 + 1906))
PIN = "f4769200b66a07e55e9062dea42d56ff130cb88f170ba048eea7bd2c162120f7"


def motion(info, tape):
    if "seed" in info:
        raise ValueError("expected a receiver's survey")
    loss, f, mesh = work.currents(info, tape)
    home = distance.directions(info["faces"])[0]
    x = current.RADIUS * (home - home[0])
    a, b = mesh.pair.T
    length = np.linalg.norm(x[a] - x[b], axis=1)
    travel = (abs(f) * length).max(axis=1)
    travel[loss > 0] = 0
    return travel, f, mesh


def pair(info, tape):
    travel, _, _ = motion(info, tape)
    start, _, _, _ = work.response.observed(info, tape)
    i, j = 36, 180
    np.testing.assert_array_equal(start[i], start[j])
    y, _ = prices.instruments(tape)
    hi = read.kinetic(y[i - 1] @ y[i - 1], 120)[1]
    lo = read.kinetic(y[j - 1] @ y[j - 1], 120)[0]
    D = max(0.0, np.sqrt(lo) - np.sqrt(hi))
    p, q = travel[i], travel[j]
    out = dict(D=D, p=p, q=q, energy=None, curvature=None)
    if min(p, q) > 0:
        out.update(
            energy=D**2 / (1 / np.sqrt(p) + 1 / np.sqrt(q)) ** 2,
            curvature=2 * D**2 / (3 * (p**-2 + q**-2) ** 2),
        )
    return out


def centered(x):
    return x - x.mean(0)


def contrast(w, y, p, alpha):
    w = centered(w)
    n = len(p)
    power = np.sum(w**2, axis=1)
    if power.sum() < 1.0e-20:
        return None
    reading = np.sum(w * y)
    error = np.sqrt(3 * power.sum())
    lower = max(0.0, reading - norm.isf(alpha) * error)
    return dict(
        reading=reading,
        error=error,
        z=reading / error,
        lower=lower,
        energy=lower**2 / (12 * n * np.sum(power / p)),
        curvature=lower**2 / (18 * n * np.sum(power / p**4)),
    )


def ordinary(info, tape, i=1, j=None, alpha=ALPHA):
    """Cuts i through j, inclusive. Edge t (zero based) connects cuts t and t+1."""
    travel, f, mesh = motion(info, tape)
    j = len(f) if j is None else j
    if not 1 <= i < j <= len(f):
        raise ValueError("invalid window")
    B = prices.kick_matrix(mesh)
    eig, U = prices.basis(B.shape, tuple(B.indices), tuple(B.indptr), tuple(B.data))
    np.testing.assert_allclose(U.T @ U, np.eye(41), atol=1e-12)
    y, z = prices.instruments(tape)
    kicks = (B @ z.T).T
    d = np.diff(y[i - 1 : j], axis=0) @ U
    move = f[i:j] @ U
    loop = kicks[i:j] @ U
    # Here differences start at a measured cut, with noise at both ends.
    n = j - i
    tau = 2 - 2 * np.cos(np.pi * np.arange(1, n + 1) / (n + 1))
    from scipy.fft import dst

    def score(residual, use_loop=True):
        variance = 3 * tau[:, None] + (prices.LOOP_VAR if use_loop else 0) * eig
        x = np.sum(dst(residual, type=1, axis=0, norm="ortho") ** 2 / variance)
        df = residual.size
        return dict(chi2=x, df=df, two_sided=2 * min(chi2.cdf(x, df), chi2.sf(x, df)))

    cuts = i + np.flatnonzero(travel[i:j])
    out = dict(
        window=[i, j],
        cuts=cuts.tolist(),
        balance=score(d - move + loop),
        omit_transfers=score(d + loop),
        omit_loops=score(d - move, False),
    )
    if len(cuts) < 2:
        return out
    p = travel[cuts]
    at = cuts - 1
    obs = y[at]
    ring = obs @ U
    norm2 = np.sum(centered(ring) ** 2)
    df = (len(cuts) - 1) * 41
    K = read.kinetic(norm2, df, alpha)[0]
    accumulated = np.cumsum(f, axis=0)[at]
    gradient = accumulated - (accumulated @ U) @ U.T
    integrated = np.cumsum(f - kicks, axis=0)[at] @ U
    out.update(
        min_chord=p.min(),
        norm=dict(
            df=df,
            norm2=norm2,
            K=K,
            upper=chi2.sf(norm2 / 3, df),
            energy=p.min() * K / len(p),
            curvature=2 * p.min() ** 4 * K / (3 * len(p)),
        ),
        transverse=contrast(integrated, ring, p, alpha),
        gradient=contrast(gradient, obs, p, alpha),
    )
    return out


def inbox(key, pin, root=HERE / "sample"):
    folder = root / key
    if any(
        records.booking.digest(folder / name) != dig
        for name, dig in pin["files"].items()
    ):
        raise ValueError("changed receipt")
    log = json.loads((folder / "home.json").read_bytes())
    with (
        np.load(folder / "pass.npz") as meters,
        np.load(folder / "versions.npz") as book,
    ):
        info, tape, _, seal = records.deliver(log, dict(meters), dict(book), 0)
    if seal != json.loads((root / "receipts.json").read_bytes())[key][0]:
        raise ValueError("wrong seal")
    return info, tape


def run():
    out = dict(alpha=ALPHA, pair={}, ordinary={})
    manifest = HERE / "sample" / "manifest.json"
    if records.booking.digest(manifest) != PIN:
        raise ValueError("different histories")
    for key, pin in json.loads(manifest.read_bytes())["cases"].items():
        info, tape = inbox(key, pin)
        if key.endswith("/quiet"):
            out["ordinary"][key] = ordinary(info, tape)
        else:
            out["pair"][key] = pair(info, tape)
    for key in json.loads((one.read.ROOT / "manifest.json").read_bytes())["cases"]:
        info, tape, _, _ = one.load(key, 0)
        out["ordinary"][key] = ordinary(info, tape)
        if key == one.KEY:
            out["selected"] = ordinary(info, tape, 15, 127)
    if len(out["ordinary"]) != 33 or "selected" not in out:
        raise ValueError("changed comparison family")
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
