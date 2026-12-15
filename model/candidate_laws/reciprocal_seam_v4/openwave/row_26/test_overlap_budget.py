"""Independent projections, threshold checks and the common positive source test."""

from itertools import combinations
import json
from math import log

import numpy as np
from flint import arb, ctx
import sympy as sp

from . import overlap_budget as c
from .test_guide_support import exact, phases


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=1e-12)


def test_sharp_minimum_and_compatible_uniform_completions():
    assert json.loads(c.OUT.read_text()) == c.receipt()
    # Reference law by the six X signs, a separate computation.
    w = c.g.SIGNS
    weight = 1 + (w[:, [0, 1, 3, 4, 5, 6]].sum(axis=1) // 2) ** 2
    close(c.raw(c.REFERENCE) * 320, weight)
    for region in c.GROUPS:
        bins, d = c.codes(region)
        assert d.sum() == 20
        assert np.all(np.bincount(bins, weights=weight) == 16)
        sites = [c.NAMES.index(i) for i in region]
        for j in range(20):
            assert len(set(map(tuple, w[bins == j][:, sites]))) == 1
        for parent in c.MAXIMAL:
            if set(region) <= set(parent):
                # Exactly the same label partition on a nested pair and its parent.
                v = c.codes(parent)[0]
                assert np.array_equal(bins[:, None] == bins, v[:, None] == v)
        # Neither allowing r to return to 1/2 nor restoring the old detector
        # keeps the same uniform refinements on the central three regions.
        if region in c.MAXIMAL:
            for raw in (
                c.raw((np.eye(7) + np.ones((7, 7))) / 14),
                c.raw(c.REFERENCE, np.ones(7)),
            ):
                assert np.abs(np.bincount(bins, weights=raw) - 1 / 20).max() > 1e-3
    # All possible doubled pairs in the two parities force the 3+1 axes.
    signs = w[::8, :4]
    reps = signs[signs[:, 0] == 1]
    parity = reps.prod(axis=1)
    for a in reps[parity == 1]:
        for b in reps[parity == -1]:
            d = 1 + ((abs(signs @ a) == 4) | (abs(signs @ b) == 4))
            assert d.sum() == 20
            correlations = signs.T @ (d[:, None] * signs) - 20 * np.eye(4)
            assert sorted(np.count_nonzero(correlations, axis=0)) == [0, 2, 2, 2]
            assert set(abs(correlations).ravel()) == {0, 4}


def test_apparatus_and_motion():
    # Project each local X/Y ray in the full product basis, then restrict
    # to a single mark. Use all normalized outcomes on each preparation.
    rows = []
    for word in c.g.SIGNS:
        v = np.array([1])
        for sign, h in zip(word, c.NAMES, strict=True):
            v = np.kron(v, [1, sign * (-1j if h == "C" else 1)])
        rows.append(v[2 ** np.arange(6, -1, -1)])
    amps = np.asarray(rows)
    close(amps.conj().T @ amps, 128 * np.eye(7))
    mode = c.transfers()
    for t in range(5, 9):
        u = c.balance.f.propagator(c.balance.a.LAYERS, 5, t)
        dy, ds = c.slopes(t)
        close(
            dy,
            np.einsum("si,aij,sj->as", amps, u @ mode @ u.conj().T, amps.conj()).real
            / 128,
        )
        for j, h in enumerate(c.GROUPS):
            bins, d = c.codes(h)
            close(c.g.local(dy, h) @ np.log(d), -ds[j])
            assert np.all(np.bincount(bins) > 0)
        assert np.all(np.linalg.eigvalsh(c.REFERENCE + mode / 32) > 0)
        assert np.all(np.linalg.eigvalsh(c.REFERENCE - mode / 32) > 0)
        close(ds[[1, 3], :2], np.array([[-1, 1], [-1, 1]]) * log(2) / 14)
    close(c.slopes(5)[1][2, :3], [2 * log(1.5) / 7, 0, -5 * log(1.5) / 112])
    close(c.slopes(6)[1][2, :3], [2 * log(1.5) / 7, log(1.5) / 7, -3 * log(1.5) / 224])
    assert np.linalg.matrix_rank(c.slopes(5)[1][:, :2], tol=1e-10) == 2


def test_six_local_products_recover_every_steady_mode():
    f = c.balance.a.F
    basis = [np.eye(7)]
    for k in (1, 2, 3):
        p = np.linalg.matrix_power(f, k)
        basis.extend(((p + p.conj().T) / 2, (p - p.conj().T) / 2j))
    basis = np.stack(basis)
    energy, modes, _ = c.balance.still_map()
    for t, det in zip(range(5, 9), (-14, 7, -21, 14), strict=True):
        u = c.balance.f.propagator(c.balance.a.LAYERS, 5, t)
        m = u @ basis @ u.conj().T
        table = [np.trace(m, axis1=1, axis2=2).real]
        for pair in c.PAIRS:
            assert any(set(pair) <= set(h) for h in c.MAXIMAL)
            i, j = map(c.NAMES.index, pair)
            table.append(2 * (np.conj(c.PHASES[i]) * m[:, i, j] * c.PHASES[j]).real)
        close(c.compare(c.raw(m)), table)
        scaled = 32 * np.asarray(table)
        assert np.array_equal(scaled, scaled.round())
        assert (sp.Matrix(scaled.astype(int)) / 32).det() == sp.Rational(det, 32768)
        reader = c.local_decoder(t)
        recovered = reader @ c.compare(c.raw(m))
        close(recovered, np.einsum("kij,bji->kb", modes, basis).real)
        assert np.abs((energy @ reader)[1:]).sum() < 28
        close(
            energy @ reader @ c.compare(c.raw(u @ c.held() @ u.conj().T)),
            c.receipt()["held_mean"] / c.g.SCALE,
        )


def test_separate_energy_readout_and_held_source():
    h = c.held()
    f = c.balance.a.F
    close(h @ np.ones(7), 0)
    close(f @ h, h @ f)
    close(h.trace(), 1)
    close(h[1, 3].real, 3 / 16)
    costs, v, decoder = c.balance.still_map()
    keys = [(8, k) for k in c.balance.STILL]
    for source in (h, v[1]):
        weights = decoder @ np.r_[1, c.balance.simulate(source, keys)]
        close(weights, c.balance.read(v, source))
        assert costs @ weights > 0.247
    close(
        costs @ decoder @ np.r_[1, c.balance.simulate(h, keys)],
        c.receipt()["held_mean"] / c.g.SCALE,
    )


def test_positive_mode_fails_at_both_neighbours_all_stops():
    with ctx.workprec(160):
        omega, z = phases()
        assert omega[1] > arb(247) / 1000
        f = exact(c.balance.a.F)
        eye = exact(np.eye(7))
        h = eye
        for j in (0, 2, 3, 4, 5, 6):
            h = h * (f - eye * z[j]) / (z[1] - z[j])
        for t in range(5, 9):
            mat = exact(c.balance.f.propagator(c.balance.a.LAYERS, 5, t))
            y = mat * h * mat.conjugate().transpose()
            for group in ("ABF", "DEG"):
                pairs = combinations(map(c.NAMES.index, group), 2)
                change = (sum(y[i, j].real for i, j in pairs) - arb(3) / 7) / 2
                assert change > arb(36) / 10000
                assert -change * arb(2).log() < -arb(249) / 100000
            s = c.slopes(t)[1]
            assert np.all(s[[1, 3], 3] < -0.00249)


def test_causal_partner_and_reconstructed_register():
    mirror = [6, 3, 2, 1, 5, 4, 0]
    p = np.eye(7)[mirror]
    w = np.eye(7)
    for pair in ("CD", "BF", "AB"):
        i, j = map(c.NAMES.index, pair)
        s = np.eye(7)
        s[[i, j]] = s[[j, i]]
        w = ((np.eye(7) + 1j * s) / (1 + 1j)) @ w
    f = c.balance.a.F
    assert np.array_equal(p @ w @ p @ w, f)
    _, modes, _ = c.balance.still_map()
    close(w @ modes @ w.conj().T, p @ modes @ p.T)
    idx = (c.g.SIGNS[:, mirror] > 0) @ 2 ** np.arange(6, -1, -1)
    close(c.raw(w @ modes @ w.conj().T), c.raw(modes)[:, idx])
    close(
        c.local_decoder(5) @ c.compare(c.raw(w @ modes @ w.conj().T)[:, idx]), np.eye(7)
    )
    # Full regional density entropy is positive at B,D for mode one.
    for u in (np.eye(7), w):
        for h in ("ABCF", "CDEG"):
            ids = list(map(c.NAMES.index, h))
            block = (u @ modes[1] @ u.conj().T)[np.ix_(ids, ids)]
            ds = log(10) * (block.trace().real - 4 / 7) + log(31 / 3) * (
                4 / 7 - block.sum().real / 4
            )
            assert ds > 0.399
    # Full regional density entropy at C, as inferred from mode weights.
    with ctx.workprec(160):
        costs, z = phases()
        assert costs[2] > arb(79) / 100
        v = eye = exact(np.eye(7))
        for j in range(7):
            if j != 2:
                v = v * (exact(f) - eye * z[j]) / (z[2] - z[j])
        for u in (eye, exact(w)):
            y = u * v * u.conjugate().transpose()
            n = sum(y[i, i].real for i in (1, 2, 3))
            total = sum(y[i, j].real for i in (1, 2, 3) for j in (1, 2, 3))
            ds = (arb(40) / 3).log() * (n - arb(3) / 7) + arb(8).log() * (
                arb(3) / 7 - total / 3
            )
            assert -arb(6866) / 100000 < ds < -arb(6865) / 100000
