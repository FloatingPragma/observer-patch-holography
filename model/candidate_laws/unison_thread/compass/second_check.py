"""Replay both deliveries by QR on equal-load rows and full meter divergence."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix

from ...chime import sphere
from ...unison_weave.continuity import endpoints
from . import archive, late
from .late_check import _close, _tails

TAIL = 0.0001


def _interval(row, power, df, n):
    stat = power / 3
    _close(
        [row["df"], row["statistic"], row["mean"]], [df, stat, (stat - df) / (4 * n)]
    )
    for key, side in (("lower", 1), ("upper", 0)):
        cost = row[key]
        p = _tails(stat, df, 2 * n * cost)[side]
        if cost > 0:
            np.testing.assert_allclose(p, TAIL, atol=1e-10, rtol=0)
        elif cost != 0 or (p < TAIL if side else p > TAIL):
            raise ArithmeticError("incorrect interval endpoint")


def _verify(info, tape, signal, earlier, packet, report):
    slots, signs = endpoints(info)
    homes, edges = len(slots), tape["lo"].shape[1]
    d = csr_matrix(
        (signs.ravel(), (np.repeat(np.arange(homes), 3), slots.ravel())),
        shape=(homes, edges),
        dtype=float,
    )
    lam, vec = np.linalg.eigh((d @ d.T).toarray())
    _close(lam[:4], [0, *([lam[1]] * 3)])
    if not lam[4] > lam[1] > 1e-6:
        raise ArithmeticError("dipole not isolated")
    v = vec[:, 1:4] / np.sqrt(lam[1:4])
    loads = sphere._codes(info)[:, 3 * 22 :: 3].T.astype(int) // 27
    x = (loads - info["initial_loads"]) @ v
    # Fix only the angular axes from the earlier load predictors, before meters.
    left, _, right = np.linalg.svd(x.T @ signal)
    axes = left @ right
    _close(x @ axes, signal)
    v = v @ axes
    gradients = d.T @ v
    quiet = (d.T @ loads.T).T == 0
    n = len(loads)
    _close([report["n"], earlier["first"], earlier["last"]], [n, 22, 21 + n])
    close = tape["close"][21:-1]
    opening = (tape["lo"][22:] + tape["hi"][22:]) / 2
    pairs, eigs = [], []
    for mask, a, b in zip(quiet, close, opening, strict=True):
        q, r = np.linalg.qr(gradients[mask])
        pair = q.T @ np.column_stack((a[mask], b[mask]))
        pairs.append(pair)
        # The polar factor converts these QR axes to the stored symmetric axes.
        u, s, vh = np.linalg.svd(r)
        eigs.append(s**2)
        i = len(pairs) - 1
        _close(
            (u @ vh).T @ pair, np.column_stack((packet["first"][i], packet["next"][i]))
        )
    first, second = np.stack(pairs).transpose(2, 0, 1)
    fraction = np.logical_not(quiet) @ np.sum(gradients**2, axis=1) / 3
    _close(packet["count"], quiet.sum(1))
    _close(packet["minimum"], np.min(eigs, axis=1))
    _close(packet["fraction"], fraction)
    _close(
        [report[k] for k in ("coverage", "noise_shared", "max_shared", "minimum_gram")],
        [quiet.mean(), fraction.mean(), fraction.max(), np.min(eigs)],
    )
    all_edges = np.where(quiet, close, opening)
    full = (d @ all_edges.T).T @ v
    rest = (all_edges**2).sum(1) - (full**2).sum(1)
    _close(packet["hybrid"], full)
    _close(packet["rest"], rest)
    stat = np.sum((first - second) ** 2) / 6
    _close(
        [report["agreement"][k] for k in ("df", "stat", "tail")],
        [3 * n, stat, min(_tails(stat, 3 * n, 0))],
    )
    _interval(report["different"], np.sum((full - full.mean(0)) ** 2), 3 * (n - 1), n)
    order = np.argsort((x**2).sum(1), kind="stable")
    k = n // 4
    for group, ids in (("low", order[:k]), ("high", order[-k:])):
        np.testing.assert_array_equal(
            np.sort(earlier[group]["labels"]), np.sort(ids + 22)
        )
        for key, z in (("first", first), ("next", second), ("hybrid", full)):
            row = report[key][group]
            _interval(row, np.sum(z[ids] ** 2), 3 * k, k)
        _interval(
            report["hybrid"][group]["outside"], rest[ids].sum(), (edges - 3) * k, k
        )
    for key in ("first", "next", "hybrid"):
        row = report[key]
        low, high = row["low"], row["high"]
        _close(
            [row["lower"], row["upper"]],
            [high["lower"] - low["upper"], high["upper"] - low["lower"]],
        )
    hybrid = report["hybrid"]
    penalty = 1.25 * hybrid["low"]["outside"]["upper"]
    exponent = np.sqrt(1 + 8 * lam[4] / lam[1]) - 3
    limit = min(1.0, (max(0.0, hybrid["lower"]) / penalty) ** (1 / exponent))
    _close([hybrid["penalty"], hybrid["positive_below"]], [penalty, limit])


def verify(root):
    root = Path(root)
    here = archive.HERE
    saved = json.loads((here / "second.json").read_bytes())
    earlier = json.loads((here / "late.json").read_bytes())
    pin = here / "second_view" / "hashes.json"
    old = here / "late_view" / "hashes.json"
    meta = json.loads(pin.read_bytes())
    previous = json.loads(old.read_bytes())
    starts = [k for k in archive.cases() if k.startswith("L3-")]
    if (
        archive.digest(root / "manifest.json")
        != archive.digest(archive.ROOT / "manifest.json")
        or saved["records"] != archive.digest(pin)
        or saved["tail"] != TAIL
        or earlier["archive"] != archive.digest(old)
        or meta["late"] != archive.digest(here / "late.json")
        or meta["plan"] != archive.digest(here / "SECOND_PLAN.md")
        or starts != list(saved["starts"])
        or starts != list(meta["files"])
    ):
        raise ValueError("changed plan or archive")
    for key in starts:
        filename = key + ".npz"
        path, prior = pin.parent / filename, old.parent / filename
        if (
            archive.digest(path) != meta["files"][key]
            or archive.digest(prior) != previous["reports"][filename]
        ):
            raise ValueError("changed projection")
        with np.load(path) as packet, np.load(prior) as data:
            payload, signal = dict(packet), data["signal"]
        for receiver, (info, tape) in zip(
            (0, 1279), late.deliveries(key, root), strict=True
        ):
            _verify(
                info,
                tape,
                signal,
                earlier["starts"][key],
                payload,
                saved["starts"][key],
            )
            print(key, receiver, "verified", flush=True)
            del info, tape


if __name__ == "__main__":
    verify(sys.argv[1])
