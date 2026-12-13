"""Replay rates and compare to explicit phases applied before native propagation."""

import json
from pathlib import Path

import numpy as np

from . import group_pulse as p
from .test_spare_rank import effect


def direct(v, g, tags, a, off):
    # Prepare all branches separately here, with no phase applied at readout.
    w = g.data[0]
    y = v.reshape(-1, 5)
    trial = []
    for z in (1j, -1j):
        pulse = y.copy()
        pulse[w[:, 9] != 1] *= z
        trial.append(pulse)
        for rows in tags:
            pulse = y.copy()
            pulse[rows] *= z
            trial.append(pulse)
    for rows in tags:
        pulse = y.copy()
        pulse[rows] -= 2 * np.outer(pulse[rows] @ a, a)
        trial.append(pulse)
    # The observed 13-outcome register keeps the arms incoherent.
    y0 = y.copy()
    for rows in tags:
        y0[rows] = 0
        pick = np.zeros_like(y)
        pick[rows] = y[rows]
        active = np.outer(pick @ a, a)
        trial.extend([active, pick - active])
    trial.append(y0)
    x = np.stack(trial, axis=2)
    g0 = p.s.p.e.m
    turns = [(np.eye(5) + q - 1j * (np.eye(5) - q)) / 2 for q in g.signs]
    for j in range(4):
        x *= np.exp(-1j * (g.data[-1] ** 2).sum(1) / 108)[:, None, None]
        for k in p.s.LAYERS[(off + j) % 4]:
            g0.gate(k, g.data, turns)(x)
    z = (abs(np.einsum("i,mrij->mrj", a, x[tags])) ** 2).sum(1)
    return z


def test_response():
    data = json.loads(Path(p.__file__).with_suffix(".json").read_bytes())
    p.verify(p.read(), data)
    g = p.s.Guide()
    tags, a = p.r.apparatus(g)
    probe = np.array([1, 2j, -2, 1j]) / np.sqrt(10)
    for off, (v, row) in enumerate(zip(p.r.f.four(), data["offsets"], strict=True)):
        y = direct(v @ probe, g, tags, a, off)

        def compare(values, value):
            assert abs(probe.conj() @ effect(values) @ probe - value) < 1e-8

        for i, key in enumerate(("plus", "minus")):
            z = y[:, 7 * i : 7 * i + 7]
            same = np.trace(z[:, 1:])
            compare(row[key]["local"], z[:, 0].sum())
            compare(row[key]["same"], same / 6)
            compare(row[key]["other"], (z[:, 1:].sum() - same) / 6)
        compare(row["flip"], np.trace(y[:, 14:20]) / 6)
        compare(row["full_mark"], y[:, 20:].sum() / 6)
        compare(row["repeat"], np.trace(y[:, 20:32:2]) / 6)

        def low(x):
            return np.linalg.eigvalsh(x)[0]

        diff = {
            j: effect(row["plus"][j]) - effect(row["minus"][j])
            for j in ("local", "same", "other")
        }
        err = 1e-5
        assert low(diff["local"]) > 0.051 + 2 * err
        assert low(diff["same"]) > 0.0064 + 2 * err
        assert low(diff["same"] - diff["other"]) > 0.0052 + 4 * err
        assert (
            np.linalg.norm(
                effect(row["weak_mark"])
                - (effect(row["plus"]["local"]) + effect(row["minus"]["local"])) / 2
            )
            < 1e-8
        )
        repeat = effect(row["repeat"])
        signed = 6 * (repeat + (effect(row["no_pulse"]) - effect(row["flip"])) / 4)
        assert low(6 * repeat) > 0.0057 + 6 * err
        assert low(signed) < -0.0069 - 9 * err
        assert -low(-signed) > 0.027 + 9 * err
