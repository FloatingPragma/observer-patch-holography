"""Independent twin readings from the high endpoints and cumulative covariance."""

from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from ...chime import sphere
from ...unison_loom import balance
from .. import records

HERE = Path(__file__).parent
ROOT = HERE / "sample"
PIN = "997c9651a9c9662f3ee743e649382082b585eb15cc8e807ad4709bafad08b0b3"


def audit(info, tape):
    D, _ = balance.design(info)
    n, T = len(D), info["passes"]
    assert (
        n == 80 and info["initial_loads"].count(0) == info["initial_loads"].count(2) > 0
    )
    assert info["final_loads"] == [1] * n
    low, high = D.argmax(0), D.argmin(0)
    words = sphere._codes(info).reshape(n, T, 3).astype(int)
    slot = (tape["lab"][:, high] == low[:, None]).argmax(2)
    high_words = words[high, np.arange(T)[:, None], slot]
    gain = high_words // 27 - high_words // 3 % 3
    # The gradient part telescopes to the last potential's Dirichlet energy.
    q = 1 - np.array(info["initial_loads"])
    np.testing.assert_array_equal(D @ gain.sum(0), q)
    potential = np.linalg.solve((D @ D.T)[1:, 1:], q[1:])
    gauss = q[1:] @ potential / 12
    C = balance.loops(info, D)
    B = 2 * C / np.abs(C).sum(0)
    z = (2 * tape["rate"][:, :, 1] - 3 * tape["rate"][:, :, 3]) / 5
    X = np.cumsum(gain - z @ B.T, axis=0)
    Y = np.vstack([(tape["lo"][1:] + tape["hi"][1:]) / 2, tape["close"][-1]])
    # Diagonalize the full covariance of the integrated loop instrument.
    m = np.arange(1, T + 1)
    tau, V = np.linalg.eigh(np.minimum.outer(m, m))
    U, s, _ = np.linalg.svd(B, full_matrices=False)
    var = (39 / 25) * tau[:, None] * s**2
    blend = var / (var + 3)
    scores = {}
    previous = np.vstack([gain[1:], np.zeros_like(gain[:1])])
    for tag in ("first", "mid"):
        w = (2 * previous if tag == "first" else previous + gain) / 12
        offset = (gain * gain).sum() / 12 if tag == "first" else 0
        P = V @ ((V.T @ w @ U) * blend) @ U.T

        def estimate(a, b, c):
            # Project to independent detector noises, preserving the common
            # first loop and, for immediate settlement, first close.
            loop = -np.cumsum(b[::-1], axis=0)[::-1] @ B
            noise_y = np.sqrt(3) * a
            noise_z = np.sqrt(39 / 25) * loop
            shared = np.r_[noise_z[0], noise_y[0] * (T == 1)]
            value = c + np.sum(a * Y + b * X)
            return value, np.sum(noise_y**2) + np.sum(noise_z**2), shared

        scores[tag] = dict(
            opening=estimate(w, 0 * w, offset),
            loop=estimate(0 * w, w, offset),
            joint=estimate(P, w - P, offset),
            difference=estimate(w, -w, 0),
        )
    return int(np.count_nonzero(gain)), gauss, scores


def check_opening(arms):
    (a, x, h), (b, y, g) = arms
    for k in ("ballots", "initial_loads", "faces", "neighbors", "partners"):
        assert a[k] == b[k]
    np.testing.assert_array_equal(sphere._codes(a)[:, :3], sphere._codes(b)[:, :3])
    np.testing.assert_array_equal(h[0], g[0])
    for k in x:
        np.testing.assert_array_equal(x[k][0], y[k][0])
    if min(a["passes"], b["passes"]) > 1:
        np.testing.assert_array_equal(x["lab"][1], y["lab"][1])
        assert not np.allclose(x["lo"][1] - x["hi"][1], y["lo"][1] - y["hi"][1])
        assert not np.allclose(x["close"][1], y["close"][1])
        assert not np.allclose(x["rate"][1], y["rate"][1])
    else:
        assert a["passes"] == b["passes"] == 1


def compare(result, value, variance):
    np.testing.assert_allclose(
        [result["value"], result["se"] ** 2], [value, variance], rtol=1e-8, atol=1e-9
    )


def test_delivered_twins():
    data = json.loads((HERE / "results.json").read_bytes())
    assert data["manifest"] == PIN == records.booking.digest(ROOT / "manifest.json")
    pins = json.loads((ROOT / "manifest.json").read_bytes())["cases"]
    seals = json.loads((ROOT / "receipts.json").read_bytes())
    assert len(pins) == len(seals) == 32 and len(data["cases"]) == 16
    counts = []
    pooled = defaultdict(list)
    for name, row in data["cases"].items():
        arms = []
        scores = []
        for suffix in ("a", "b"):
            key = f"shuttle/{name}/{suffix}"
            info, tape, hands, receipt = records.receive(ROOT, key, pins[key])
            assert receipt == seals[key] and [r["receiver"] for r in receipt] == [0, 79]
            arms.append((info, tape, hands))
            moves, gauss, arm = audit(info, tape)
            assert (
                row[suffix]["moves"] == moves
                and row[suffix]["writes"] == info["passes"]
            )
            np.testing.assert_allclose(row[suffix]["gauss"], gauss, atol=1e-9)
            scores.append(arm)
        check_opening(arms)
        delta = row["a"]["moves"] - row["b"]["moves"]
        sign = 1 if delta >= 0 else -1
        contrast = row["contrast"]
        assert contrast["more"] == ("a" if sign == 1 else "b")
        assert contrast["moves"] == abs(delta)
        counts.append(abs(delta))
        np.testing.assert_allclose(contrast["gauss"], 0, atol=1e-9)
        for tag, meters in scores[0].items():
            for k, (a, p, x) in meters.items():
                b, q, y = scores[1][tag][k]
                compare(row["a"][tag][k], a, p)
                compare(row["b"][tag][k], b, q)
                report = contrast[tag][k]
                np.testing.assert_allclose(report["shared_cov"], x @ y, atol=1e-9)
                # Subtract shared components before taking their norm.
                v = (p - x @ x) + (q - y @ y) + np.sum((x - y) ** 2)
                compare(report, sign * (a - b), v)
                pooled[tag, k].append((sign * (a - b), v))
    out = data["pooled"]
    assert out["starts"] == len(counts) == 16 and out["ties"] == counts.count(0)
    assert out["sum"]["moves"] == sum(counts) and out["mean"]["moves"] == np.mean(
        counts
    )
    lower = []
    for (tag, k), items in pooled.items():
        total, variance = np.sum(items, axis=0)
        for label, n in (("sum", 1), ("mean", 16)):
            report = out[label][tag][k]
            compare(report, total / n, variance / n**2)
            np.testing.assert_allclose(
                report["z"], total / np.sqrt(variance), atol=1e-9
            )
        if k == "joint":
            lower.append((total - 5 * np.sqrt(variance)) / 16)
    assert len(lower) == 2 and out["clears_both"] == (min(lower) >= 0)
    np.testing.assert_allclose(out["mixture_lower"], min(lower), atol=1e-9)
