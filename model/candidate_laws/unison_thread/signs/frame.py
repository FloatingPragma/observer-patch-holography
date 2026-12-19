"""Prospective tests of two electrical calibrations, separately for each trace."""

import json
import sys
import numpy as np
from scipy.stats import chi2
from . import frame_run, phase_wave, read, select

BASE = frame_run.BASE
M = 8192


def stacked(y):
    return np.vstack((y.real.T, y.imag.T))


def centered(y):
    x = stacked(y)
    return (x - x.mean(1, keepdims=True)) / np.sqrt(3)


def basis(x):
    left_axes, s, r = np.linalg.svd(x, full_matrices=False)
    if s[3] < 1e-6 or s[3] - s[4] < 1e-8 or np.max(abs(r[:4].sum(axis=1))) > 1e-9:
        raise ValueError("unresolved directions")
    return left_axes[:, :4].T, s[:4], r[:4].T


def residual_axes(direct, fixed):
    nuisance = np.column_stack([stacked(fixed), stacked(1j * fixed)])
    left, s, _ = np.linalg.svd(nuisance, full_matrices=False)
    q = left[:, s > 1e-10]
    y = centered(direct)
    a, values, b = basis(y - q @ (q.T @ y))
    if np.max(abs(a @ nuisance)) > 1e-8:
        raise ArithmeticError("residual sees the electrical span")
    return a, values, b, q.shape[1]


def rank_score(value):
    return dict(minimum=value, upper_bound=float(chi2.sf(value**2, 4)))


def block(direct, fixed, turn, answers=None):
    a, s, b = basis(centered(direct - fixed))
    left_axes, p, r, n = residual_axes(direct, fixed)
    summary = dict(surface=s.tolist(), span_removed=n, residual=p.tolist())
    if answers is not None:
        fit = float(np.sum((a @ centered(answers - fixed) @ b - np.diag(s)) ** 2))
        fourth = float(
            np.linalg.svd(left_axes @ centered(answers) @ r, compute_uv=False)[3]
        )
        summary.update(
            surface_error=fit,
            surface_upper=float(chi2.sf(fit, 16)),
            additive=rank_score(fourth),
        )
    lower = np.inf
    best = np.inf
    for k in range(M):
        rotate = np.exp(-2j * np.pi * k / M * turn)
        u, signal, v = basis(centered(direct * rotate))
        lower = min(lower, float(signal[3]))
        if answers is not None:
            projected = u @ centered(answers * rotate) @ v
            val = float(np.linalg.svd(projected, compute_uv=False)[3])
            if val < best:
                best, index = val, k
    summary["forecast_grid_minimum"] = lower
    if answers is not None:
        correction = float(np.pi * np.linalg.norm(turn * answers) / (M * np.sqrt(3)))
        summary["phase"] = dict(
            **rank_score(max(0.0, best - correction)),
            grid=best,
            index=index,
            correction=correction,
        )
    return summary


def channel(y, k):
    return y[..., k] + 1j * y[..., k + 1]


def panel(score=False):
    info, tape = frame_run.inputs()
    x = tape["lo"][0] - tape["hi"][0]
    direct = read.predict(info, tape["lab"], x, 11)
    fixed = read.predict(info, tape["lab"], x, 11, circulation=False)
    turn = phase_wave.accumulated(info, tape["lab"])
    result = dict(
        inputs={
            f: select.digest(BASE / f)
            for f in ("manifest.json", "contacts.json", "opening.npz")
        },
        plan=frame_run.pin()["plan"],
        grid=M,
        cut=0.01 / 6,
    )
    if score:
        first = json.loads((BASE / "forecast.json").read_bytes())
        if any(first[k] != v for k, v in result.items()):
            raise ValueError("changed forecast")
        y = np.load(BASE / "answers.npy", allow_pickle=False)
        if y.shape != direct.shape or not np.isfinite(y).all():
            raise ValueError("wrong answers")
        result["answers"] = select.digest(BASE / "answers.npy")
    for name, k in (("three", 0), ("two", 2)):
        out = block(
            channel(direct, k),
            channel(fixed, k),
            turn,
            channel(y, k) if score else None,
        )
        if score:
            for field, v in first[name].items():
                np.testing.assert_allclose(out[field], v, atol=1e-8, rtol=1e-10)
        result[name] = out
    return result


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["score"]):
        raise SystemExit("usage: frame [score]")
    print(json.dumps(panel(bool(sys.argv[1:])), indent=1, allow_nan=False))
