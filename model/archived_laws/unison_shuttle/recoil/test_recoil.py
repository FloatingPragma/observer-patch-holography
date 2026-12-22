"""Independently count incoming masses and fit with cumulative error covariances."""

from collections import defaultdict
import json

import numpy as np
from scipy.linalg import solve_triangular
from scipy.stats import chi2

from ...unison_loom import balance
from ..relay.test_paths import Arm
from . import read


def deliveries(info, tape, arm):
    """Build the incoming order directly. A moving mass retains (1-v)/(1+v)."""
    xyz, reported = read.tracks(info, tape)
    a, b = arm.low, arm.high
    ballots = info["ballots"]
    base = sorted(
        range(len(a)),
        key=lambda e: sorted([ballots[a[e]], ballots[b[e]]], reverse=True),
        reverse=True,
    )
    n = len(xyz)
    m = np.array(info["initial_loads"])
    mass = np.repeat((m[:, None] == [0, 2])[None, :, :], 3, axis=0).astype(float)
    radii = np.array([1 / 32, 1 / 64, 1 / 128])
    energy = []
    rays = 0
    check = {}
    for t, load in enumerate(arm.start):
        delta = load[a] - load[b]
        score = delta * tape["close"][t - 1] - abs(delta) / 2 if t else np.zeros(len(a))
        order = sorted(base, key=score.__getitem__, reverse=True)
        depth = [0] * n
        back = {}
        for e in reversed(order):
            i, j = a[e], b[e]
            back[e] = max(depth[i], depth[j])
            depth[i] = depth[j] = 1 + back[e]
        layers = max(depth)
        old = mass.sum(1)
        slots = [0] * n
        for e in order:
            i, j = a[e], b[e]
            assert arm.slots[t, i, slots[i]] == j and arm.slots[t, j, slots[j]] == i
            slots[i] += 1
            slots[j] += 1
            if not arm.gain[t, e]:
                continue
            if arm.old_low[t, e] == 1:
                i, j = j, i
            assert np.all(mass[:, i].sum(1) > 0)
            meet = abs(arm.old_high[t, e] - arm.old_low[t, e]) == 2
            check[t, i, j] = (t + (layers - back[e] - 1) / layers, 1 / layers, meet)
            if meet:
                assert (mass[:, j].sum(1) > 0).all()
                mass[:, j] = 0
                rays += 4
            else:
                v = radii * layers * np.linalg.norm(xyz[i] - xyz[j])
                assert not mass[:, j].any() and np.max(v) < 1
                mass[:, j] = mass[:, i] * ((1 - v) / (1 + v))[:, None]
                rays += 2
            mass[:, i] = 0
        np.testing.assert_array_equal(
            mass > 0, np.broadcast_to(arm.end[t, :, None] == [0, 2], mass.shape)
        )
        energy.append(old - mass.sum(1))
    assert {(t, i, j): (time, slot, c) for t, time, slot, i, j, c in reported} == check
    return np.array(energy), mass.sum((1, 2)), rays


def prices(info, tape, f):
    """Diagonalize the covariance of cumulative loop errors, then form GLS."""
    C = balance.loops(info, balance.design(info)[0])
    B = 2 * C / abs(C).sum(0)
    T = len(f)
    z = (2 * tape["rate"][:, :, 1] - 3 * tape["rate"][:, :, 3]) / 5
    y = np.vstack([(tape["lo"][1:] + tape["hi"][1:]) / 2, tape["close"][-1]])
    x = np.cumsum(f - z @ B.T, axis=0)
    L = np.tri(T)
    tau, V = np.linalg.eigh(L @ L.T)
    U, s, _ = np.linalg.svd(B, full_matrices=False)
    d = (13 / 25) * tau[:, None] * s**2
    blend = d / (1 + d)
    j = x + V @ ((V.T @ (y - x) @ U) * blend) @ U.T
    for tag in ("first", "mid"):
        H = np.eye(T, k=-1)
        H = (H + H if tag == "first" else H + np.eye(T)) / 12
        c = (f * f).sum(1) / 12 if tag == "first" else 0
        D = H @ L
        raw = 3 * (H @ H.T) * (f @ f.T)
        loop = (39 / 25) * (D @ D.T) * ((f @ B) @ (f @ B).T)
        design = ((H @ V)[:, :, None] * (f @ U)[:, None, :]).reshape(T, -1)
        joint = (design * (3 * blend).ravel()) @ design.T
        for sensor, r, cov in [
            ("opening", y, raw),
            ("loop", x, loop),
            ("joint", j, joint),
        ]:
            yield tag, sensor, (f * (H @ r)).sum(1) + c, cov


def audit(data, row):
    for name, A in (("one", data[:, :2].sum(1, keepdims=True)), ("two", data[:, :2])):
        Q, R = np.linalg.qr(A)
        y = data[:, 2]
        coeff = np.linalg.solve(R, Q.T @ y)
        stat = np.linalg.norm(y - Q @ (Q.T @ y)) ** 2
        df = len(y) - A.shape[1]
        tail = chi2.sf(stat, df)
        r = row[name]
        np.testing.assert_allclose(coeff, r["scales"], rtol=1e-7, atol=1e-7)
        np.testing.assert_allclose(
            [stat, tail], [r["chi2"], r["tail"]], rtol=1e-7, atol=1e-10
        )
        assert df == r["df"] and r["rejected"] == (tail < 0.01 / 468)


def test_all_panels():
    report = json.loads((read.HERE / "budget.json").read_bytes())
    assert report["manifest"] == read.records.booking.digest(
        read.ROOT / "manifest.json"
    )
    pooled = defaultdict(list)
    for name, info, tape in read.records.cases(read.ROOT):
        arm = Arm(info, tape)
        energy, mass, rays = deliveries(info, tape, arm)
        rows = report["cases"][name]
        good = np.flatnonzero((arm.gain != 0).any(1) & (np.arange(info["passes"]) > 0))
        for i, label in enumerate(("32", "64", "128")):
            row = rows[label]
            np.testing.assert_allclose(row["energy"], energy[:, i], atol=1e-11)
            np.testing.assert_allclose(
                row["geometry"]["remaining"], mass[i], atol=1e-11
            )
            assert rays == row["geometry"]["ray_count"]
        for k, sensor, y, C in prices(info, tape, arm.gain):
            chol = np.linalg.cholesky(C[np.ix_(good, good)])
            for i, label in enumerate(("32", "64", "128")):
                key = f"{label}/{k}/{sensor}"
                panel = solve_triangular(
                    chol, np.column_stack((energy[:, i], y))[good], lower=True
                )
                audit(panel, rows[label]["reports"][key])
                pooled[key].append(panel)
    assert len(pooled) == 18
    for k, panels in pooled.items():
        assert len(panels) == 12
        audit(np.vstack(panels), report["pooled"][k])
