"""Can a single receiver resolve the work comparison over several closings?"""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.optimize import nnls
from scipy.stats import norm

from ...unison_loom import relativity as kg
from ..causal_clock import records
from ..wall_clock import replication
from . import drive, floor, loop

LIMIT = norm.isf(0.01 / (136 * 4))


def weights(margin, cov):
    if max(margin) <= 0:
        return np.zeros_like(margin)
    root = np.linalg.cholesky(cov.mean(0))
    w = nnls(root.T, np.linalg.solve(root, margin))[0]
    slack = cov.mean(0) @ w - margin
    if min(slack) < -1e-7 or max(abs(w * slack)) > 1.0e-7:
        raise ArithmeticError("incorrect design")
    return w / w.sum()


def settings(gain, inst, model, price, turns):
    n = len(model)
    k = inst["k"][:8]
    theta = 2 * np.arcsin(k / 6)
    D = (theta + 2 * np.pi * np.repeat(turns, (3, 5))) / (24 * np.tan(theta / 2))
    A = 2 * D * model
    minimum = model**2 @ D
    margin = minimum - price.max(1)
    alpha = inst["alpha"][:8]
    lower = np.tril(np.ones((n, n)))
    steps = lower @ lower.T
    K = (alpha * k * k / 3)[:, None, None] * steps
    L = np.linalg.solve(K + 1.5 * np.eye(n), K)
    area = 6 / abs(inst["C"]).sum(0)
    # Covariance of the linearized electric levels. Subtract the
    # shared electric noise twice using each endpoint of the work.
    level = 1.5 * np.einsum("iu,ju,uij->ij", A, A, L)
    flux = gain[:n] @ inst["P"][:, :8]
    paid = lower[:, :, None] * flux
    after = np.zeros_like(paid)
    after[:, :-1] = paid[:, 1:]
    costs = []
    for denom, cross in [(12, after / 4), (24, (paid + after) / 8)]:
        common = np.einsum("iu,uik,jku->ij", A, L, cross)
        noise = lower * np.sum(gain[:n] ** 2, axis=1) / denom @ lower.T
        costs.append(0.24 * (area @ area) + level + noise - common - common.T)
    cov = np.array(costs)
    return weights(margin, cov), A, minimum, cov, L


def read(info, tape):
    n = min(len(tape["close"]) - 1, 24)
    table = records.words(info, kg.layout(info))
    gain = table[:, :, 2] - table[:, :, 0]
    inst = kg.instrument(info)
    model, price, _, err = floor.prior(info, tape["lo"] - tape["hi"], inst, gain, n)
    P = inst["P"][:, :8]
    opening = (tape["lo"] + tape["hi"]) / 2
    y = (opening[1 : n + 1] + tape["close"][:n]) @ P / 2
    rate = tape["rate"][:n]
    G = ((0.4 * rate[:, :, 1] - 0.6 * rate[:, :, 3]) * inst["sgn"]) @ inst["V"][:, :8]
    integrated = np.cumsum(gain[:n] @ P - inst["k"][:8] * G / 3, axis=0)
    area = 6 / abs(inst["C"]).sum(0)
    wallet = loop.work.available(tape, gain, area)
    charge = wallet["opening"] + wallet["payments"][:, :n].T
    out = dict(check=err)
    for branch, turns in [("ball", [2, 3]), ("slow", [2, 2])]:
        w, A, m, cov, L = settings(gain, inst, model, price, turns)
        if not np.any(w):
            out[branch] = None
            continue
        combined = integrated + np.einsum("uij,ju->iu", L, y - integrated)
        gap = w @ ((np.sum(combined * A, axis=1) - m)[:, None] - charge)
        var = w @ cov @ w
        # Raw independent noise coefficients with the weighted price per step.
        raw, variance = floor.observe(
            tape, gain, inst, A * w[:, None], None, True, prices=w[::-1].cumsum()[::-1]
        )
        difference = max(max(abs(gap - (raw - w @ m))), max(abs(var - variance)))
        if difference > 1e-7:
            raise ArithmeticError("wrong reading or noise")
        out[branch] = dict(
            weights=w.tolist(),
            control=difference,
            expected=(w @ (m[:, None] - price)).tolist(),
            gap=gap.tolist(),
            variance=var.tolist(),
            z=(gap / np.sqrt(var)).tolist(),
            lower=(gap - LIMIT * np.sqrt(var)).tolist(),
        )
    return out


def external(args):
    key, books, info, tape, _, _ = replication.deliveries(args)
    return key, (books, read(info, tape))


def run(root, workers):
    with ProcessPoolExecutor(workers) as pool:
        other = dict(pool.map(external, replication.tasks(root)))
    replication.combine(other, lambda rows: len(rows))
    rows = {k: r[1] for k, r in other.items()}
    for _, key, info, tape in loop.receipts():
        rows[key] = read(info, tape)
    if len(rows) != 136:
        raise ValueError("different sample")
    return dict(limit=LIMIT, cases=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    output = run(args.root, args.workers)
    (drive.HERE / "history.json").write_text(
        json.dumps(output, indent=1, allow_nan=False) + "\n"
    )
