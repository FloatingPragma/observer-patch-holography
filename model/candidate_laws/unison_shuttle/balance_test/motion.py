"""Conditional first moves and paired outlet meters in ordinary L3 deliveries."""

from hashlib import sha256
import json
from math import log
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit, logsumexp

from ...chime import sphere
from ...unison_loom import reader
from .. import records
from ..transit import surveys

HERE = Path(__file__).parent
SEEDS = ("717002", "818010", "919006", "1020040", "1130007", "1240030")
GRID = [0.0] + [s * 2.0**j for j in range(-6, 4) for s in (-1, 1)]
CUTOFF = log(36 / 0.01)


def delivery(root, seed):
    manifest = (root / "manifest.json").read_bytes()
    pin = HERE.parent / "relays" / "held_l3"
    if seed != SEEDS[-1]:
        info, tape, digest = surveys.open_survey(root, 1279)
    else:
        assert manifest == (pin / "manifest.json").read_bytes()
        assert (root / "receipts.json").read_bytes() == (
            pin / "receipts.json"
        ).read_bytes()
        key = f"shuttle/L3-{seed}/quiet"
        case = json.loads(manifest)["cases"][key]
        folder = root / key
        for file, d in case["files"].items():
            assert records.booking.digest(folder / file) == d
        logbook = json.loads((folder / "home.json").read_bytes())
        with (
            np.load(folder / "pass.npz") as data,
            np.load(folder / "versions.npz") as book,
        ):
            info, tape, _, seal = records.deliver(logbook, dict(data), dict(book), 1279)
        assert seal in json.loads((pin / "receipts.json").read_bytes())[key]
        digest = sha256(manifest).hexdigest()
    assert len(info["faces"]) == 1280 and "seed" not in info
    assert set(info["final_loads"]) == {1}
    key = f"shuttle/L3-{seed}/quiet"
    receipts = json.loads((root / "receipts.json").read_bytes())[key]
    receipt = next(r for r in receipts if r["receiver"] == 1279)
    assert receipt["last_repair"] == info["passes"]
    return info, tape, dict(manifest=digest, receiver=receipt)


def exposures(Y, slots):
    """Row k indexes the trial at label k+1. Its guide is at label k."""
    power = np.square(Y)[:, slots].sum(axis=2)
    means = np.zeros_like(power)
    for lag in range(2, 10):
        means[lag:] += power[:-lag]
    means /= 3 * np.clip(np.arange(len(Y)) - 1, 1, 8)[:, None]
    u = np.maximum(means - 3, 0)
    return u / (3 + u)


def samples(info, tape):
    mesh = reader.layout(info)
    T = info["passes"]
    words = sphere._codes(info).reshape(mesh.n, T, 3).transpose(1, 0, 2)
    first = words[:, :, 0].astype(int)
    loads = first // 27
    charge = loads - 1
    assert np.array_equal((words[:-1, :, -1] // 3) % 3, loads[1:])
    lab = tape["lab"]
    peer = np.asarray(info["neighbors"])
    lookup = {tuple(pair): e for e, pair in enumerate(mesh.pair.tolist())}
    slots = np.array(
        [
            sorted(lookup[min(i, j), max(i, j)] for j in adj)
            for i, adj in enumerate(peer)
        ]
    )
    other = mesh.pair[slots].sum(2) - np.arange(mesh.n)[:, None]
    Y = (tape["lo"] + tape["hi"]) / 2
    U = exposures(Y, slots)

    # Count once at the charged home, independent of address and priority.
    t, i = np.nonzero(charge[1:])
    t = t + 1
    j = lab[t, i, 0]
    both = (lab[t, j, 0] == i) & (charge[t, j] == 0)
    t, i, j = t[both], i[both], j[both]
    e = slots[i, (other[i] == j[:, None]).argmax(1)]
    assert np.array_equal(mesh.pair[e].sum(1), i + j)
    q = charge[t, i]
    w = first[t, i]
    assert (w // 9 % 3 == 1).all()
    left, right = w // 3 % 3, w % 3
    assert np.array_equal(first[t, j], 27 + 9 * (1 + q) + 3 * right + left)
    move = left == 1
    assert np.array_equal(right, np.where(move, 1 + q, 1))
    source = q * np.where(i < j, 1, -1)
    actual = np.where(tape["lo"][t, e] > tape["hi"][t, e], 1, -1)
    assert np.array_equal(move, actual == -source)
    assert np.all(move != (actual == source))
    motions = (t + 1, i, j, q, U[t, j] - U[t, i], np.where(move, 1, -1))

    # Select before the guiding errors, independent of the observed ranks.
    active = charge != 0
    count = active[:, peer].sum(2)
    star = active & (count == 0) & np.all(count[:, peer] == 1, axis=2)
    t, i = np.nonzero(star[1:])
    t = t + 1
    j, k = other[i, :2].T
    a, b = slots[i, :2].T
    q = charge[t, i]
    sa = q * np.where(i < j, 1, -1)
    sb = q * np.where(i < k, 1, -1)
    guide = sa * tape["close"][t - 1, a] - sb * tape["close"][t - 1, b]
    opening = sa * Y[t, a] - sb * Y[t, b]
    rank = (lab[t, i] == j[:, None]).argmax(1) < (lab[t, i] == k[:, None]).argmax(1)
    assert np.all(guide != 0) and np.array_equal(rank, guide > 0)
    assert np.all(rank != (-guide > 0))
    guides = (t + 1, i, j, k, q, U[t, j] - U[t, k], guide - opening)
    return motions, guides


def interval(F, y, motion):
    """Invert a stopped conditional likelihood mixture. Return both endpoints."""
    v = float(F @ F)
    s = float(F @ y)
    if not v:
        return dict(score=s, information=v, log_e=0.0, interval=[None, None])

    def ll(beta):
        if motion:
            z = F * beta / 2
            return beta * s / 2 - float((np.logaddexp(z, -z) - log(2)).sum())
        return (beta * s - beta * beta * v / 2) / 12

    mixture = float(logsumexp([ll(x) for x in GRID]) - log(len(GRID)))

    def gap(x):
        return mixture - ll(x) - CUTOFF

    anchor = max(GRID, key=ll)
    assert gap(anchor) < 0
    bounds = []
    for d in (-1, 1):
        if motion and not np.any(d * F * y < 0):
            bounds.append(None)
            continue
        span = 1.0
        while gap(anchor + d * span) < 0:
            span *= 2
        bounds.append(float(brentq(gap, anchor, anchor + d * span)))
    return dict(score=s, information=v, log_e=mixture, interval=bounds)


def summarize(rows, T, motion):
    labels = rows[0]
    q, F, y = rows[-3:]
    digest = sha256()
    for column in rows:
        digest.update(column.astype("<f8").tobytes())
    out = dict(digest=digest.hexdigest(), terminal=int((labels == T).sum()))
    for key, mask in (("plus", q > 0), ("minus", q < 0), ("both", q != 0)):
        out[key] = dict(
            n=int(mask.sum()),
            flat=int((F[mask] == 0).sum()),
            **interval(F[mask], y[mask], motion),
        )
        if motion:
            out[key]["moves"] = int((y[mask] > 0).sum())
    intervals = [out[c]["interval"] for c in ("plus", "minus", "both")]
    lower = max((a for a, b in intervals if a is not None), default=None)
    upper = min((b for a, b in intervals if b is not None), default=None)
    out["common"] = [lower, upper]
    if motion:
        out["unit_probability"] = [
            0.0 if lower is None else float(expit(lower)),
            1.0 if upper is None else float(expit(upper)),
        ]
    return out


def run(roots):
    results = {}
    for seed, root in zip(SEEDS, roots, strict=True):
        info, tape, pin = delivery(root, seed)
        print("verified", seed, file=sys.stderr, flush=True)
        m, g = samples(info, tape)
        T = info["passes"]
        results[seed] = dict(
            **pin, motion=summarize(m, T, True), guide=summarize(g, T, False)
        )
        print(seed, len(m[0]), len(g[0]), file=sys.stderr, flush=True)
        del info, tape
    return dict(
        plan=sha256((HERE / "MOTION_PLAN.md").read_bytes()).hexdigest(),
        grid=GRID,
        cutoff=CUTOFF,
        histories=results,
    )


if __name__ == "__main__":
    print(json.dumps(run(list(map(Path, sys.argv[1:]))), indent=1, allow_nan=False))
