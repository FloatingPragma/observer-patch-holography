"""Replay the source, native selectors and receiver counts using the independent chamber builder."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm
import sympy as sp

from .. import check_source_comparisons as survey
from .certificate import certify

HERE = Path(__file__).resolve().parent


def signed_sources(words, frame, h):
    groups = {}
    for i, w in enumerate(words):
        groups.setdefault(
            (w[:2], tuple(sorted(w[2:4])), tuple(sorted(w[4:]))), []
        ).append(i)
    spec = survey.read(survey.MASS / "released_source/central-variance.json")
    contrasts = []
    energies = []
    for source in (spec, spec["independent_comparison"]):
        sharp = np.zeros(len(words))
        for k, ids in enumerate(groups.values()):
            sharp[ids] = float(F(source["selector_weights"].get(str(k), "0"))) / len(
                ids
            )
        energies.append(h.diagonal() @ sharp)
        contrasts.append((frame**2) @ ((frame**2).T @ sharp))
    a, b = energies
    return {
        "weighed": (contrasts[0] + 2 * contrasts[1]) / 3,
        "equal_energy": (b * contrasts[0] - a * contrasts[1]) / (a + b),
    }


def audit():
    if not __debug__:
        raise ValueError("Enable the receipt assertions")
    data = survey.read(HERE / "result.json")
    settings = survey.read(HERE / "settings.json")
    assert (
        sha256((HERE / "settings.json").read_bytes()).hexdigest()
        == data["reference_settings_sha256"]
    )
    owners, edges, words, fields, perms, h18, levels, frame = survey.chamber()
    assert data["manifest_sha256"] == survey.PIN and data["owners"] == owners
    swaps = [sp.eye(30)[p, :] for p in perms]
    certified, bound = certify(sp.Matrix(h18) / 18, swaps, settings)
    assert (
        certified == data["references"]
        and bound == data["centered_generator_norm_bound"]
    )
    numerators, _, _ = survey.optical(owners, edges, fields)
    read = data["receiver"]
    bins = [F(s) for s in read["bins"]]
    project = np.array([[F(int(n), 81) == b for n in numerators] for b in bins])
    assert np.all(project.sum(axis=0) == 1)
    score = np.array([float(F(s)) for s in read["scores"]])
    h = h18 / 18
    assert np.allclose(score @ project, fields[:, 0] ** 2 / 18)
    arms = signed_sources(words, frame, h)
    n = read["virtual_copies_per_arm"]
    assert n == 2**26 and read["observer"] == 203 and read["local_mark"] == 5
    for name, delta in arms.items():
        bank = read["comparisons"][name]
        energy = h.diagonal() @ delta
        assert (
            abs(energy - bank["source_energy"]) < 1e-12
            and abs(score @ project @ delta - energy) < 1e-12
        )
        pos, neg = np.array(bank["counts"])
        assert min(pos.min(), neg.min()) >= 0 and pos.sum() == neg.sum() == n
        estimate = score @ (pos - neg) / n
        width = np.ptp(score) * (sqrt(log(400) / n) + 2e-7)
        assert (
            abs(estimate - bank["estimated"]) < 1e-12 and abs(estimate - energy) < width
        )
        assert np.allclose(
            bank["simultaneous_99"],
            [estimate - width, estimate + width],
            rtol=0,
            atol=1e-14,
        )
    predicted = []
    counted = []
    for name, recipe in data["references"].items():
        beta = float(F(name))
        start = np.zeros_like(h)
        for weight, setting in zip(recipe["quotas"], settings, strict=True):
            v = np.zeros(30)
            if isinstance(setting, int):
                v[setting] = 1
            else:
                edge, i, j, sign = setting
                assert perms[edge][i] == j
                v[i], v[j] = 1, sign
            start += weight * np.outer(v, v) / (v @ v * recipe["denominator"])
        actual = (frame.T @ start @ frame).diagonal()
        x = expm(-beta * h)
        thermal = x / x.trace()
        assert (
            np.linalg.norm(frame @ np.diag(actual) @ frame.T - thermal, ord="nuc")
            < recipe["selector_trace_norm_upper"]
        )
        modular = -(frame * np.log(actual)) @ frame.T
        for arm, delta in arms.items():
            observed = modular.diagonal() @ delta
            assert (
                abs(observed - read["comparisons"][arm]["ideal_entropy_slope"][name])
                < 1e-9
            )
        counts = np.array(read["reference_readout"]["banks"][name]["counts"])
        assert counts.min() >= 0 and counts.sum() == n
        counted.append(score @ counts / n)
        predicted.append(score @ project @ thermal.diagonal())
    low, high = read["reference_readout"]["contrast_99"]
    assert low < predicted[1] - predicted[0] < high < 0
    assert abs((high + low) / 2 - (counted[1] - counted[0])) < 1e-12
    # A control with erased parity signs loses the energy-axis dependence of the log.
    erased = (frame**2).T @ start.diagonal()
    assert np.ptp(-np.log(erased) - beta * levels) > 0.1
    print(
        "Two positive 30-setting references, 203's four source banks and two thermal banks verified."
    )


if __name__ == "__main__":
    audit()
