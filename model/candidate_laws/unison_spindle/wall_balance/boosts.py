"""Area differences at a single station that cancel time acceleration."""

import json
import numpy as np

from ...unison_loom import moment_map, relativity as kg
from .. import field_transfer as transfer
from ..dipole_clock import bulk
from . import areas, collar, examples, history, power

TAIL = 0.01 / (20 * 320 * 3)


def probes(info, inst, model):
    rotation = areas.trace_map(info, inst, model)
    rows = []
    for n in moment_map.bearings(info):
        e, v = collar.frame(n)
        f = examples.chart
        # Quadratics give exact derivatives by symmetric differences.
        rows.append(
            [
                f(n),
                (f(n + e) - f(n - e)) / 2,
                (f(n + v) - f(n - v)) / 2,
                f(e) + f(-e) - f(v) - f(-v),
                (f(e + v) + f(-e - v) - f(e - v) - f(-e + v)) / 2,
            ]
        )
    R = np.array(rows) @ rotation
    lengths = np.sum(R[0] ** 2, axis=1)
    np.testing.assert_allclose(lengths[[1, 3]], lengths[[2, 4]], atol=1e-12)
    np.testing.assert_allclose(
        R @ R.transpose(0, 2, 1),
        np.broadcast_to(np.diag(lengths), (len(R), 5, 5)),
        atol=1e-11,
    )
    return R, lengths


def limits(samples, R, lengths):
    # Columns give f, two gradient components and two trace-free differences.
    W = R / np.sqrt(lengths)[None, :, None]
    n = len(samples)
    norms = np.einsum("nij,jk,nik->ni", W, samples.T @ samples, W) / 1.5
    bounds = []
    for i, j, upper in ((0, 1, True), (1, 3, False), (3, 5, True)):
        mu = history.endpoint(
            norms[:, i:j].sum(1), np.full(len(R), n * (j - i)), TAIL, upper
        )
        bounds.append(1.5 * lengths[i] * mu / n)
    f, G, H = bounds
    return (2 * G - np.sqrt(f * H)) / 3, np.array(bounds).T


def differences(P, R):
    f, x, y, h, k = R @ P.T
    return (2 * (x * x - y * y) - f * h) / 3, (4 * x * y - f * k) / 3


def check_trajectory(info, tape, model, R):
    inst, src, _ = transfer.prepare(info, tape["lo"][0] - tape["hi"][0])
    args = {k: v[..., :8] for k, v in src.items()}
    predicted, B = bulk.evolve(model, **args)
    P = predicted[2:-1:3]
    power_mean = []
    for r in R:
        power_mean.append(np.mean(np.hypot(*differences(P, r))))
    # Independently contract angular projections of the improved stress.
    wave = examples.first_closing(info, inst, src, model)
    for n, r in zip(moment_map.bearings(info), R, strict=True):
        f = collar.field(wave, 0.0, n)
        E = collar.frame(n)
        S = E @ (2 * np.outer(f["grad"], f["grad"]) - f["f"] * f["hess"]) @ E.T / 3
        a, b = differences(P[:1], r)
        np.testing.assert_allclose(
            [a[0], b[0]], [S[0, 0] - S[1, 1], 2 * S[0, 1]], atol=1e-11
        )
    return np.array(power_mean)


def run():
    out = {}
    for tag in power.PINS:
        for key, info, tape, *_ in power.receipts(tag):
            cal, a, b, _ = power.projected(info, tape)
            R, lengths = probes(info, kg.instrument(info), cal["model"])
            lower, terms = limits((a + b) / 2, R, lengths)
            estimate = check_trajectory(info, tape, cal["model"], R)
            row = out[key] = dict(
                positive=int((lower > 0).sum()),
                lower=lower.tolist(),
                endpoints=terms.tolist(),
                conditional=estimate.tolist(),
                min_margin=float(np.min(estimate - lower)),
            )
            print(
                key,
                row["positive"],
                round(max(lower), 6),
                round(row["min_margin"], 6),
                flush=True,
            )
    return dict(pins=power.PINS, tail=TAIL, cases=out)


if __name__ == "__main__":
    (power.HERE / "boosts.json").write_text(
        json.dumps(run(), indent=1, allow_nan=False) + "\n"
    )
