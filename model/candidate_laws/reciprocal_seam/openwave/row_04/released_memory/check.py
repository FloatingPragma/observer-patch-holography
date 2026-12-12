"""Replay the joint records against frames from separate charge and field readings."""

import json
from math import exp
from fractions import Fraction as Q

import numpy as np

from ...row_23.released_onset import prediction
from . import measure as m


def joint(table):
    """Linear statistic. Every failure and every spectator class counts."""
    data = np.asarray(table)
    m.require(
        data.shape == (4, 2, 4, 3) and data.min() >= 0 and data.dtype.kind in "iu",
        "counts",
    )
    n = data.sum(axis=-1)
    m.require(np.all(n.sum(axis=-1) == m.TRIALS), "missing trials")
    contrast = (2 * data[..., 0] - n) / m.TRIALS
    return contrast[:, 0] - 1j * contrast[:, 1]


def score(frame, records):
    """Average equatorial overlap, with one fixed frame per spectator word."""
    m.require(frame.shape == (4,) and np.max(abs(abs(frame) - 1)) < 1e-12, "frame")
    return float(0.5 + 0.5 * np.real(np.vdot(m.TAGS, records @ frame.conj())) / 4)


def forecast(i, n, phi, linear, light):
    j, k = sorted({0, 1, 2} - {i})
    phase = n * linear[i] + np.sin(n * phi) @ light[:, i, :]
    loss = (1 - np.cos(n * phi)) @ light[:, i, i]
    angles = phase[i] + 2 * np.array([0, phase[j], phase[k], phase[j] + phase[k]])
    return np.exp(-loss - 1j * angles)


def replay(data):
    _, phi, linear, light = prediction.calibrate()
    m.require(data["manifest_sha256"] == prediction.MANIFEST, "run identity")
    m.require(
        data["tags"] == ["1", "-1", "i", "-i"]
        and data["spectator_bits"] == ["00", "10", "01", "11"]
        and data["settings"] == ["1", "i"]
        and data["outcomes"] == ["blank", "word 0", "word 1"],
        "dictionary",
    )
    m.require(data["trials_per_setting"] == m.TRIALS, "trials")
    m.require([tuple(r["owners"]) for r in data["results"]] == list(m.PAIRS), "targets")
    out = []
    for i, r in enumerate(data["results"]):
        m.require([x["wait"] for x in r["banks"]] == list(m.WAITS), "waits")
        banks = []
        for x in r["banks"]:
            n = x["wait"]
            z = forecast(i, n, phi, linear, light)
            frame = z / abs(z)
            ctrl = {
                "release": z,
                "fresh_or_marked": z * 0,
                "twice_kick": z**4,
                "isolated": np.repeat(z[0], 4),
            }
            m.require(set(x["observed"]) == set(ctrl), "controls")
            errors = []
            for name, bank in x["observed"].items():
                records = joint(bank["counts"])
                reference = np.outer(m.TAGS, ctrl[name]) / 4
                errors.append(abs(records - reference).max())
                np.testing.assert_allclose(
                    m.opt(m.decode(bank["counts"])), bank["scores"], atol=6e-10, rtol=0
                )
            m.require(max(errors) < 0.00010, "optical forecast")
            hit = joint(x["observed"]["release"]["counts"])
            # Repeat the unmodified birth for every input. This replacement
            # even retains the ordinary birth's spectator correlations.
            replacement = np.repeat(hit[:1], 4, axis=0)
            S = score(frame, hit)
            m.require(abs(score(frame, replacement) - 0.5) < 1e-14, "fresh birth")
            m.require(S > 0.94 and abs(S - x["ideal"][-1]) < 0.0003, "fixed frames")
            banks.append([n, round(S, 9), round(float(max(errors)), 10)])
        first = r["banks"][1]["observed"]["release"]
        m.require(
            m.certify(first["counts"], r["moments"][2]) == r["certificate"], "floor"
        )
        m.require(
            Q(r["certificate"]["all_wait_floor"]) > Q(94, 100), "floor comparison"
        )
        out.append(banks)
    size = 3 * len(m.WAITS) * 4 * 4 * 2 * 4
    risk = size * 2 * exp(-m.TRIALS * 1e-8 / 2)
    m.require(risk < 2e-15, "joint concentration")
    return out


if __name__ == "__main__":
    for banks in replay(json.loads(m.OUT.read_bytes())):
        print(min(x[1] for x in banks), max(x[2] for x in banks))
