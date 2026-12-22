"""Retrospective common complex waveform before the measured electrical rotation."""

import json
import numpy as np
from scipy.stats import chi2
from . import wave_predict as predict, read, select
from .wave_run import N, HOME


def accumulated(info, lab):
    mesh = select.Mesh(info)
    a, b = mesh.ends.T
    integrated = np.zeros(len(a), int)
    current = np.zeros_like(integrated)
    turn = np.zeros((N, mesh.size), int)
    for t, (words, peers) in enumerate(zip(read.journal(info), lab, strict=True)):
        for corners, edges, back in mesh.rings:
            turn[t, corners] = (integrated[edges] * np.where(back, -1, 1)).sum(axis=1)
        code = words[a, (peers[a] == b[:, None]).argmax(1)].astype(int)
        current += code // 3 % 3 - code // 27
        integrated += current
    return turn


def phases(info, lab):
    return np.exp(-1j * accumulated(info, lab)[..., None] * np.array([1 / 9, -1 / 6]))


def undo(y, rot):
    z = (y[..., ::2] + 1j * y[..., 1::2]) * rot
    return np.stack([z.real, z.imag], axis=-1).reshape(y.shape)


def report():
    info, tape = predict.data()
    direct, fixed, *_ = predict.model(info, tape, [])
    rot = phases(info, tape["lab"])
    np.testing.assert_allclose(abs(rot), 1, atol=1e-12)
    np.testing.assert_allclose(
        undo(fixed, rot), np.broadcast_to(fixed[0], fixed.shape), atol=1e-10
    )
    target = predict.centered(undo(direct, rot))
    u, s, v = np.linalg.svd(target, full_matrices=False)
    left = u[:, :4].T
    right = v[:4].T
    np.testing.assert_allclose(right.sum(0), 0, atol=1e-10)
    path = HOME / "answers.npy"
    if (
        select.digest(path)
        != json.loads((HOME / "results.json").read_bytes())["answers"]
    ):
        raise ValueError("wrong reading")
    y = np.load(path, allow_pickle=False)
    measured = left @ predict.centered(undo(y, rot)) @ right
    observed = np.linalg.svd(measured, compute_uv=False)
    single_complex = float(observed[2:] @ observed[2:])
    error = float(np.sum((measured - np.diag(s[:4])) ** 2))
    return dict(
        source=select.digest(path),
        predicted=s[:4].tolist(),
        actual=observed.tolist(),
        surface_error=error,
        surface_tail=float(chi2.sf(error, 16)),
        rank_two_residual=single_complex,
        upper_bound=float(chi2.sf(single_complex, 8)),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
