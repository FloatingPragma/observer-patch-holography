"""Test the two fixed predictions against loop answers on one ordinary sphere."""

import json
from pathlib import Path
import sys
import numpy as np
from scipy.stats import chi2
from . import wave_run as run, wave_predict as predict, select

HOME = run.HOME


def export(root, dest):
    info, c, close, y = run.deliver(root, "ordinary")
    orig, tape = predict.data()
    if (
        info != orig
        or (root / "manifest.json").read_bytes()
        != (HOME / "manifest.json").read_bytes()
    ):
        raise ValueError("different preparation")
    for k in ("lo", "hi", "lab"):
        np.testing.assert_array_equal(c[k][: len(tape[k])], tape[k])
    np.testing.assert_array_equal(close, tape["close"])
    np.save(dest, y, allow_pickle=False)


def scores(z, prediction):
    values = np.linalg.svd(z, compute_uv=False)
    gap = float(values[1:] @ values[1:])
    error = float(np.sum((z - prediction) ** 2))
    return dict(
        projected=z.tolist(),
        singular=values.tolist(),
        surface_error=error,
        surface_upper=float(chi2.sf(error, 16)),
        best_single=gap,
        single_upper_bound=float(chi2.sf(gap, 12)),
        single_log_upper=float(chi2.logsf(gap, 12)),
    )


def report():
    before = HOME / "forecast.json"
    frozen = json.loads(before.read_bytes())
    if frozen["inputs"] != predict.source() or frozen["edges"]:
        raise ValueError("different panel")
    direct, fixed, _, _, u, v, s = predict.model(*predict.data(), [])
    np.testing.assert_allclose(s[:4], frozen["singular"], atol=1e-9)
    prediction = u.T @ predict.centered(direct - fixed) @ v
    np.testing.assert_allclose(prediction, np.diag(s[:4]), atol=1e-9)
    path = HOME / "answers.npy"
    values = np.load(path, allow_pickle=False)
    if values.shape != direct.shape or not np.isfinite(values).all():
        raise ValueError("invalid answers")
    z = u.T @ predict.centered(values - fixed) @ v
    return dict(
        forecast=select.digest(before),
        answers=select.digest(path),
        **scores(z, prediction),
    )


if __name__ == "__main__":
    if len(sys.argv) == 3:
        export(Path(sys.argv[1]), Path(sys.argv[2]))
    else:
        print(json.dumps(report(), indent=1, allow_nan=False))
