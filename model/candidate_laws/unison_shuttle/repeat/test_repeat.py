"""Rebuild the forecast and all meter coefficients directly from both sealed records."""

import json
import numpy as np
from scipy.sparse import csr_matrix

from ...chime import ports
from ...unison_loom import balance, reader
from ..cycles.prices import calibrate
from ..relay.test_paths import Arm
from . import read


def prediction(info, tape, f):
    mesh = reader.layout(info)
    U = reader.pulses(ports.H[mesh.port], (tape["lo"][0] - tape["hi"][0]) / np.sqrt(12))
    E = np.zeros_like(U)
    rows = []
    for g in f:
        old = E[:, :3, :3].trace(axis1=1, axis2=2).imag
        _, grad = reader.loops_and_gradient(mesh, U)
        E = E + g[:, None, None] * reader.Y - grad / 3
        new = E[:, :3, :3].trace(axis1=1, axis2=2).imag
        U = U @ reader.drift(E)
        rows.append((g @ (2 * old + g) / 12, g @ (old + new) / 12))
    return np.array(rows).T


def detectors(info, tape, f):
    """Solve one scalar question at a time by the independent tridiagonal method."""
    n = len(f)
    opening = (tape["lo"] + tape["hi"]) / 2
    y = np.vstack((opening[1:], tape["close"][-1]))[:n]
    Z = tape["rate"][:n] @ np.array([0, 0.4, 0, -0.6])
    C = balance.loops(info, balance.design(info)[0])
    B = csr_matrix(2 * C / abs(C).sum(0))
    A = np.eye(n) - np.eye(n, k=-1)
    electric = np.cumsum(f - (B @ Z.T).T, axis=0)
    vals, errors = {}, {}

    def record(name, value, point, corners):
        vals.setdefault(name, []).append(value)
        errors.setdefault(name, []).append(
            np.r_[np.sqrt(3) * point.ravel(), np.sqrt(39) * corners.ravel() / 5]
        )

    for first in (True, False):
        for j, g in enumerate(f):
            w = np.zeros_like(f, dtype=float)
            if j:
                w[j - 1] = g / (6 if first else 12)
            if not first:
                w[j] = g / 12
            fixed = (g @ g) / 12 if first else 0.0
            record("opening", fixed + (w * y).sum(), w, np.zeros_like(Z))
            loop = -np.cumsum(w[::-1], axis=0)[::-1] @ B
            record("loop", fixed + (w * electric).sum(), np.zeros_like(y), loop)
            eta = calibrate(B, w)
            point = w - A.T @ eta
            corners = -eta @ B
            value = fixed + (point * y + eta * f).sum() + (corners * Z).sum()
            record("joint", value, point, corners)
    return {
        k: (np.reshape(vals[k], (2, n)), np.stack(x) @ np.stack(x).T)
        for k, x in errors.items()
    }


def test_repeat():
    report = json.loads((read.HERE / "result.json").read_bytes())
    assert report["manifest"] == read.records.booking.digest(
        read.ROOT / "manifest.json"
    )
    results = {}
    for name, info, tape in read.records.cases(read.ROOT):
        row = report["cases"][name]
        n = min(24, info["passes"])
        assert row["labels"] == n
        f = Arm(info, tape).gain[:n]
        pred = prediction(info, tape, f)
        np.testing.assert_allclose(pred, row["predictions"], atol=1.0e-8)
        readings = detectors(info, tape, f)
        variance = readings["joint"][1].diagonal().reshape(2, n).sum(0)
        w = np.where(
            variance > 0, np.maximum(-pred.max(0), 0) / np.maximum(variance, 1.0e-12), 0
        )
        np.testing.assert_allclose(w, row["weights"], atol=1.0e-8)
        np.testing.assert_array_equal(np.flatnonzero(w) + 1, row["selected"])
        for key, (values, cov) in readings.items():
            for j, k in enumerate(("first", "mid", "upper")):
                if j == 2:
                    val = w @ values.max(0)
                    var = sum(
                        w[i] * w[t] * cov[i::n, t::n].max()
                        for i in range(n)
                        for t in range(n)
                    )
                else:
                    val = w @ values[j]
                    v = np.zeros_like(values)
                    v[j] = w
                    var = v.ravel() @ cov @ v.ravel()
                actual = row[key][k]
                np.testing.assert_allclose(
                    [val, var], [actual["value"], actual["se"] ** 2], atol=1.0e-8
                )
                if (key, k) == ("joint", "upper"):
                    results[name] = val, var
    assert len(results) == 24
    for name, row in [(None, report["primary"]), *report["omit"].items()]:
        total, var = np.sum([v for k, v in results.items() if k != name], axis=0)
        z = -total / np.sqrt(var)
        np.testing.assert_allclose(
            [total, np.sqrt(var), z],
            [row["value"], row["sd_bound"], row["score"]],
            atol=1.0e-8,
        )
        assert (z >= 5) == row["clears_five"]


def test_empty():
    empty = read.short({"passes": 0}, {})
    result = read.combine({"a": empty, "b": empty})
    assert not result["primary"]["clears_five"]
    assert result["primary"]["score"] is None and result["omit_range"] is None
