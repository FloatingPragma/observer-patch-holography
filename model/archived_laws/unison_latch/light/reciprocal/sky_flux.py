"""Predict opening dipoles from earlier Latch reports, with a conditional beam bound."""

import json
from math import log
from pathlib import Path

import numpy as np

from ....unison_loom import maxwell_sky as sky, balance
from ....unison_reply import front, packet
from ..refinement import holdout, read
from ..windows import held
from . import current, fresh

OUT = Path(__file__).with_suffix(".json")
DIPOLES = [0, 1, 2, 8, 9, 10]
PENALTY = log(2 * 14 / 0.01)


def inputs():
    for group, archive in (
        ("held", held.load()),
        ("fresh", fresh.load()),
        ("holdout", holdout.trials()),
    ):
        for arm, (i, t, h) in archive:
            if group == "holdout" and arm[1] != -1:
                continue
            yield group, arm[0], i, t


def meters(lo, hi, close, gain):
    """One scalar per seam. Row t uses just rows before t. Include one extra prediction."""
    if not (lo.shape == hi.shape == close.shape == gain.shape):
        raise ValueError("record lengths")
    m = np.zeros(lo.shape[1])
    means = [m]
    for lower, upper, c, f in zip(lo, hi, close, gain, strict=True):
        x = (lower + upper) / 2 - m
        d = (lower - upper) / 2
        if np.any(d == 0) or not np.isin(f, [-1, 0, 1]).all():
            raise ValueError("invalid contact")
        extra = 1 - f * f + 2 * (abs(m) - m * f)
        m = c - x * np.sqrt(1 + extra / (x * x + d * d))
        if not np.isfinite(m).all():
            raise ValueError("nonfinite")
        means.append(m)
    return np.array(means)


def compare(p, y):
    """Variance 3 at opening. Stop after any complete write, without peeking ahead."""
    P = np.cumsum(np.sum(p * p, axis=1))
    S = np.cumsum(np.sum(p * y, axis=1))
    score = (S - P / 2) / 3
    signal = np.maximum(0.0, S - P / 2 - 3 * PENALTY)
    bound = np.divide(signal**2, P, out=np.zeros_like(P), where=P > 0)
    z = (y - p) / np.sqrt(3.0)
    return dict(
        power=float(P[-1]),
        observed_dot=float(S[-1]),
        log_ratio=float(score[-1]),
        final_lower=float(bound[-1]),
        prefix_lower=float(bound.max()),
        best_write=int(bound.argmax() + 1) if bound.max() > 0 else None,
        residual_sq=float(np.sum(z * z)),
        n=z.size,
    )


def history(info, t):
    mesh = current.layout(info)
    w = read.words(info)
    gain = front._gains(mesh, w, t["lab"])
    m = meters(t["lo"], t["hi"], t["close"], gain)
    D, _ = balance.design(info)
    W, V, *_ = sky.instrument(info)
    loads = w[:, :, 0] // 27
    fresh_start = loads[0]
    # Form the gradient forecast from earlier closing words only.
    end = w[:, :, -1] // 3 % 3
    change = np.vstack([np.zeros_like(fresh_start), end - fresh_start])
    np.testing.assert_array_equal(loads - fresh_start, change[:-1])
    grad = change @ V[:, :3]
    check = m @ D.T - change
    if np.max(abs(check)) > 1e-7:
        raise ValueError("scalar inversion lost Gauss balance")
    projected = m @ W[:, DIPOLES]
    np.testing.assert_allclose(projected[:, :3], grad, atol=1e-7, rtol=0)
    # Score only observed openings, never append a fictitious post-consent reading.
    p = projected[:-1]
    g = grad[:-1]
    y = ((t["lo"] + t["hi"]) / 2) @ W[:, DIPOLES]
    # Independent detector. Compare the circulation of loop readings with
    # the force obtained by subtracting the gain from the electric update.
    C = balance.loops(info, D)
    B = C * (6 / abs(C).sum(axis=0))
    kick = -(B.T @ W[:, 8:11]) / 3
    z = (2 * t["rate"][:, :, 1] - 3 * t["rate"][:, :, 3]) / 5
    implied = (np.diff(m, axis=0) - gain) @ W[:, 8:11]
    cov = (39 / 25) * (kick.T @ kick)
    err = np.linalg.solve(np.linalg.cholesky(cov), (z @ kick - implied).T).T
    gram = g.T @ g
    transverse = float(np.trace(gram) - np.linalg.eigvalsh(gram)[-1])
    energy = (p * p).sum(axis=1)
    return dict(
        level=info["level"],
        writes=len(w),
        max_gauss_error=float(np.max(abs(check))),
        load=compare(g, y[:, :3]),
        six=compare(p, y),
        transverse=transverse,
        opposite_null_floor=4 * transverse / 3,
        loops=dict(n=err.size, sq=float((err * err).sum())),
        ball_floor=float(energy.sum() / 3),
        cone_floor=float(0.7 * energy.sum()),
        records=[
            dict(
                write=j + 1,
                mean=q.tolist(),
                opening=x.tolist(),
                ball_floor=float(a / 3),
                cone_floor=float(0.7 * a),
            )
            for j, (q, x, a) in enumerate(zip(p, y, energy, strict=True))
        ],
    )


def report():
    books = [held.paths("held")[0], fresh.paths("fresh")[0], holdout.BOOK]
    cases = {}
    for label, seed, i, t in inputs():
        cases[str(seed)] = dict(archive=label, **history(i, t))
    if len(cases) != 14:
        raise ValueError("expected 14 ordinary openings")
    return dict(
        receipts={b.name: packet.digest(b) for b in books},
        log_threshold=PENALTY,
        cases=cases,
    )


if __name__ == "__main__":
    data = report()
    for seed, v in data["cases"].items():
        print(
            seed,
            v["writes"],
            *(
                round(v[j][k], 4)
                for j in ("load", "six")
                for k in ("log_ratio", "final_lower", "prefix_lower")
            ),
            round(v["transverse"], 4),
            round(v["cone_floor"], 5),
            round(v["loops"]["sq"] / v["loops"]["n"], 2),
        )
    OUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
