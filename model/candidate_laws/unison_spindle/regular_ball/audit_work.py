"""Independent SVD, other contact endpoint and cumulative Gaussian estimator."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import svd
from scipy.special import gammainccinv

from ...chime import sphere
from ...unison_loom import relativity as kg
from ..wall_clock import replication
from . import drive, loop, work


def channels(info, tape):
    mesh = kg.layout(info)
    code = sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    high = code[mesh.pair[:, 1], :, mesh.slot[:, 1]].T
    gain = high % 3 - high // 9 % 3
    np.testing.assert_array_equal(gain, high // 27 - high // 3 % 3)
    C, sgn = kg.oriented(info)
    area = 6 / np.bincount(np.array(info["faces"]).ravel())
    U, k, W = svd(C * np.sqrt(area), full_matrices=False)
    ids = np.argsort(k)[1:9]
    k = k[ids]
    P = U[:, ids]
    V = W[ids].T * np.sqrt(area[:, None])
    alpha = 13 * np.sum(V**2, axis=0) / 25
    A = (tape["lo"] + tape["hi"]) / 2
    T = tape["rate"]
    G = ((0.4 * T[:, :, 1] - 0.6 * T[:, :, 3]) * sgn) @ V
    y = (A[1:] @ P + tape["close"][:-1] @ P) / 2
    start = area @ (5 - T[0, :, 0] - T[0, :, 2]) / 5
    prices = np.array(
        [
            np.sum(gain * (A + gain / 2), axis=1) / 6,
            np.sum(gain * (A + tape["close"]), axis=1) / 12,
        ]
    )
    budget = start + prices.cumsum(1).T
    z = (tape["lo"][0] - tape["hi"][0]) / np.sqrt(12)
    return gain, k, P, V, alpha, G, y, area, budget, z


def limits(data, ref):
    gain, k, P, V, alpha, G, y, area, budget, z = data
    cash = (
        budget[:-1]
        + np.sqrt((gain[:-1] ** 2).sum(1).cumsum()[:, None] / [12, 24]) * work.Z
    )
    high = cash.max(1)
    cap = high + np.linalg.norm(area) * np.sqrt(0.24) * work.Z
    generous = high - ref["opening"] + 2 * sum(area)
    n = len(y)
    integral = np.tril(np.ones((n, n)), -1) + np.eye(n) / 2
    D = k * (z @ P + (integral @ y) / 3)
    L = G[1:] - k * y / 6
    worst = 0.0
    for name, turns in work.BRANCHES.items():
        electric, accum, direct, over = np.zeros((4, n))
        for i, b in enumerate([slice(0, 3), slice(3, 8)]):
            h = k[b].mean() / 3
            theta = np.arccos(1 - h * h / 2)
            c = (theta + 2 * np.pi * turns[i]) / (12 * np.sin(theta))
            r = np.sqrt(2 * gammainccinv((3 + 2 * i) / 2, work.TAIL))

            def norm(x):
                return np.linalg.norm(x[:, b], axis=1)

            electric += (
                c * (1 - (h / 2) ** 2) * np.maximum(norm(y) - r * np.sqrt(1.5), 0) ** 2
            )
            accum += (
                c
                * np.maximum(
                    norm(D) - r * h * np.sqrt(1.5 * np.sum(integral**2, axis=1)), 0
                )
                ** 2
            )
            radius = r * np.sqrt(3 * np.max(alpha[b]) + 1.5 * (h / 2) ** 2)
            direct += c * np.maximum(norm(L) - radius, 0) ** 2
            over += c * (norm(L) + radius) ** 2
        share = np.where(
            electric > cap,
            -1,
            np.minimum(
                1.0,
                (np.sqrt(over) + np.sqrt(np.maximum(0, cap - electric)))
                / (np.sqrt(accum) + np.sqrt(over)),
            ),
        )
        test = dict(
            lower_excess=max(electric + accum - cap),
            generous_excess=max(electric + accum - generous),
            loop_excess=max(electric + direct - cap),
            upper_share=min(share),
            required_scale=max((electric + accum) / cap),
        )
        for key, val in test.items():
            expected = ref[name][key]
            worst = max(worst, abs(val - expected) / (1 + abs(expected)))
            if (val > 0) != (expected > 0):
                raise ArithmeticError("changed classification")
    return worst


def floor_check(info, data, ref):
    gain, k, P, V, alpha, G, y, area, budget, z = data
    n = ref["n"]
    C, sgn = kg.oriented(info)
    f = gain[:n]
    inst = dict(P=P, V=V, C=C, sgn=sgn)
    model = kg.source(kg.layout(info), z, f, inst)
    pred = kg.propagate(**model, k=k)[2::3]
    steps = f @ P - k * G[:n] / 3
    integrated = steps.cumsum(0)
    cov = np.minimum.outer(np.arange(1, n + 1), np.arange(1, n + 1))
    # Fuse independent estimates of the same sequence, each expressed
    # in electric levels. L multiplies the direct paired levels.
    L = np.array(
        [
            np.linalg.solve(K + 1.5 * np.eye(n), K)
            for K in (alpha * k * k / 3)[:, None, None] * cov
        ]
    )
    fit = integrated + np.einsum("ijk,ki->ji", L, y[:n] - integrated)
    theta = np.arccos(1 - k * k / 18)
    worst = 0.0
    for branch, orders in [("ball", [2] * 3 + [3] * 5), ("one", [1] * 8)]:
        row = ref[branch]
        cost = (theta + 2 * np.pi * np.array(orders)) / (12 * np.tan(theta / 2) * 2)
        electric = (pred**2) @ cost
        i = row["label"] - 1
        np.testing.assert_allclose(electric[i], row["electric"], atol=1e-8, rtol=1e-9)
        a = 2 * cost * pred[i]
        paid = np.zeros((n + 1, 8))
        paid[: i + 1] = f[: i + 1] @ P
        cross = np.array([paid[1:] / 4, (paid[:-1] + paid[1:]) / 8])
        base = 0.24 * (area @ area) + np.sum(f[: i + 1] ** 2) / np.array([12, 24])
        for label, reading, mat in [
            ("paired", y, np.broadcast_to(np.eye(n), L.shape)),
            ("combined", fit, L),
        ]:
            num = a @ reading[i] - electric[i] - budget[i]
            var = (
                base
                + 1.5 * (a * a) @ mat[:, i, i]
                - 2 * np.einsum("i,ik,jki->j", a, mat[:, i], cross)
            )
            for key, value in [
                ("variance", var),
                ("value", num),
                ("z", num / np.sqrt(var)),
            ]:
                worst = max(worst, max(abs(value - row[label][key]) / (1 + abs(value))))
    return worst


def read(name):
    return json.loads((drive.HERE / (name + ".json")).read_bytes())


def run(root):
    original = read("work")["panels"]
    other = read("loop")["panels"]["clock"]
    local = read("floor")["cases"]
    remote = read("validation")["panels"]
    result = {}
    for panel, key, info, tape in loop.receipts():
        row = other[key]["work"] if panel == "clock" else original[panel][key]
        data = channels(info, tape)
        result[key] = dict(
            limit=limits(data, row), tangent=floor_check(info, data, local[key])
        )
    for args in replication.tasks(root):
        key, _, info, tape, _, _ = replication.deliveries(args)
        row = remote[args[0].name]["cases"][key]
        result[key] = dict(tangent=floor_check(info, channels(info, tape), row))
    if len(result) != 136 or max(max(r.values()) for r in result.values()) > 1e-7:
        raise ArithmeticError("missing or inconsistent comparisons")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    output = run(parser.parse_args().root)
    (drive.HERE / "audit_work.json").write_text(
        json.dumps(output, indent=1, allow_nan=False) + "\n"
    )
