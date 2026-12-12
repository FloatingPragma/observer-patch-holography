"""Rebuild the conclusions from the returned observations and the ring geometry."""

import json
from math import log
from pathlib import Path

import numpy as np
from scipy.special import entr

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.modular.measure import (
    CHARGES,
    phase_masks,
    preparations,
    current,
)


DATA = json.loads(Path(__file__).with_name("readings.json").read_text())
ROWS = DATA["rows"]


def ring():
    # Unsorted placement (hole, lower), spectator colours all identical.
    words = [(h, (h + t) % 5) for h in range(5) for t in (2, 3)]
    gaps = np.array([0.9975871780, 0.9620856482])
    ops = np.zeros((5, 2, 10, 10))
    joint = np.zeros((5, 5, 10, 10))
    split = np.zeros((5, 10, 10))
    for e in range(5):
        edge = {e, (e + 1) % 5}
        witnesses = {(e + 2) % 5, (e - 1) % 5}
        for i, w in enumerate(words):
            n = len(witnesses - set(w))
            change = [k for k, x in enumerate(w) if x in edge]
            if not change:
                assert n == 0
                joint[e, 0, i, i] = 1
                continue
            (k,) = change
            joint[e, n, i, i] = joint[e, n + 2, i, i] = 0.5
            target = tuple(next(iter(edge - {x})) if x in edge else x for x in w)
            if target in words:
                assert n == 2
                j = words.index(target)
                ops[e, k, i, j] = gaps[k]
                joint[e, 2, i, j] = gaps[k] / 2
                joint[e, 4, i, j] = -gaps[k] / 2
                # Opposite owner reports vacancy in the O2 branch.
                if w[0] == (e + 3) % 5:
                    split[e, i, i] = 0.5
                    split[e, i, j] = -gaps[k] / 2
            else:
                assert n == 1
    return joint, ops, split


def test_all_directions():
    J, x, split = ring()
    B = -x.sum((0, 1)) / 2
    slope, _ = current(B)
    np.testing.assert_allclose(slope.sum(1), x.sum(0))
    np.testing.assert_allclose(phase_masks().sum(1), np.tile(np.eye(10), (2, 1, 1)))
    J0 = J.trace(axis1=-2, axis2=-1) / 10
    np.testing.assert_allclose(J0, 0.2)
    extra = np.concatenate(
        (J[:, :4], J[:, 4:] - split[:, None], split[:, None]), axis=1
    )
    F0 = extra.trace(axis1=-2, axis2=-1) / 10
    cells = np.stack([J[:, :3].sum(1), J[:, 3:].sum(1)], axis=1)

    def tangents():
        for i in range(10):
            if i:
                yield np.diag(np.eye(10)[i] - np.eye(10)[0])
            for j in range(i):
                a = np.outer(np.eye(10)[i], np.eye(10)[j])
                yield a + a.T
                yield 1j * (a - a.T)

    basis = np.stack(list(tangents()))
    assert len(basis) == 99

    def vary(m):
        return np.einsum("...ij,tji->t...", m, basis).real

    energy = vary(B)
    ds = -(
        vary(cells) * np.log(np.stack([J0[:, :3].sum(1), J0[:, 3:].sum(1)], axis=1))
    ).sum((1, 2))
    dj = -(vary(J) * np.log(J0)).sum((1, 2))
    df = -(vary(extra) * np.log(F0)).sum((1, 2))
    np.testing.assert_allclose(ds, log(1.5) * energy, atol=1e-12)
    np.testing.assert_allclose(dj, 0, atol=1e-12)
    np.testing.assert_allclose(df, log(2) * energy, atol=1e-12)


def test_five_records():
    J, x, _ = ring()
    for name, rho in preparations(x.sum(0)):
        y = np.einsum("ekij,ji->ek", J, rho).real
        np.testing.assert_allclose(y, ROWS[name]["joint"], atol=2e-9)
        e = y[:, 3:].sum(1)
        s = np.sum(entr(e) + entr(1 - e))
        assert abs(ROWS[name]["neighbours"] - np.sum(entr(y)) + s) < 1e-8
        assert abs(50 + e.sum() - ROWS[name]["energy"]) < 1e-8
        assert abs(log(1.5) * (e.sum() - 2) - ROWS[name]["parity_slope"]) < 1e-8


def test_two_launches():
    for row in ROWS.values():
        pilot = np.array(DATA["ports"]["pilot_bins"]) / DATA["scale"]
        phases = pilot[:, None, None] * np.arange(1, 3)[None, :, None] * CHARGES / 18
        reader = np.sin(phases) * pilot[:, None, None] * CHARGES / 2
        assert np.max(np.abs(np.linalg.inv(reader)).sum(axis=2)) < 4.13e6
        blank, active, back, swap = np.array(row["return_bins"], float).T
        odd = ((active - blank) - (swap - back)).T / (2 * DATA["scale"])
        readings = np.array([np.linalg.solve(a, y) for a, y in zip(reader, odd)])
        assert abs(row["energy"] - 52 + readings.sum() / 2) < 3e-6
        assert abs(row["from_light"] - 52 + readings.sum() / 2) < 1e-8
    assert abs(ROWS["same_work"]["weak"]) > 0.13
    assert abs(ROWS["same_weak_light"]["weak"]) < 1e-10
    assert ROWS["same_weak_light"]["energy"] > 52.008


def test_finite_release():
    t = DATA["exposure"]
    error = DATA["clock_error"] / t + 8 * t * t / 6
    assert 5 * error < 0.00129
    for name, row in ROWS.items():
        if name == "imaginary":
            continue
        a, b = np.array(row["released"])
        v = ((a - b) / (2 * t)).sum(1)
        np.testing.assert_allclose(row["sum_currents"], v, atol=5 * error)
        assert abs(row["energy"] - 52 + v.sum() / 2) < 0.00129


def test_shift_sender():
    pilot = np.array(DATA["ports"]["pilot_bins"]) / DATA["scale"]
    for row in ROWS.values():
        g = pilot
        x1 = (
            -2
            * np.array(row["opposite_signed_bins"])
            / DATA["scale"]
            / (g * np.sin(3 * g / 18))
        )
        y = np.array(row["return_bins"])[:, 0] @ [-1, 1, 1, -1] / DATA["scale"]
        x4 = (y / g - np.sin(g / 18) * x1) / (4 * np.sin(4 * g / 18))
        np.testing.assert_allclose([sum(x1), sum(x4)], row["sum_currents"], atol=1e-9)
    assert DATA["ports"]["opposite_gain"] < 505
