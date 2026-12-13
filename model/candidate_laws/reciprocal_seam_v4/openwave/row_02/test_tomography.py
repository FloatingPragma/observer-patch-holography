"""Audit one-end cyclicity, the two-stop inverse, and the common shift."""

from itertools import permutations
import json
from math import log
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from ...runner import check
from . import tomography as r

DATA = json.loads(Path(r.__file__).with_name("tomography.json").read_bytes())


def test_endpoint_volume_all_orders_with_arbitrary_site_phases():
    rng = np.random.default_rng(214)
    t = np.linspace(0.35, 0.79, 5)
    for order in permutations(range(5)):
        u = np.eye(6, dtype=complex)
        for j in order:
            c, s = np.cos(t[j]), 1j*np.sin(t[j])
            u[j], u[j+1] = c*u[j]+s*u[j+1], s*u[j]+c*u[j+1]
            u *= np.exp(1j*rng.normal(size=(6, 1)))
        cols = np.column_stack([np.linalg.matrix_power(u, n)[:, 0] for n in range(6)])
        _, upper = np.linalg.qr(cols)
        predicted = np.r_[1, np.cumprod(np.sin(t))]
        np.testing.assert_allclose(abs(upper.diagonal()), predicted, atol=1e-12, rtol=0)


def test_all_spacings_and_invisible_offset_from_full_generators():
    check(r.read(), DATA)
    assert DATA["common_price"] is DATA["electron_rest_energy"] is None
    _, links = r.t.wiring()
    rng = np.random.default_rng(r.SEED)
    for name in ("-1", "0"):
        panel = DATA["panels"][name]
        s, pos, _ = r.t.book(links, int(name))
        u = r.native(s, pos)
        # Reconstruct the native generator from swaps in path order.
        order = np.argsort(pos)
        identity = np.eye(r.N)
        shifted = half = identity
        for layer in s.layers:
            field = np.diag(s.electric)
            exchange = sum(identity-identity[s.swaps[k]] for k in layer)*np.pi/4
            shifted = expm(-1j*(field+exchange+0.73*identity)) @ shifted
            half = expm(-1j*(field+exchange/2)) @ half
        shifted = shifted[order, :][:, order]
        half = half[order, :][:, order]
        np.testing.assert_allclose(shifted, np.exp(-6j*0.73)*u, atol=1e-13, rtol=0)
        prob = r.banks(u)
        np.testing.assert_allclose(prob, r.banks(shifted), atol=1e-13, rtol=0)
        assert np.max(abs(r.banks(half)-prob)) > 0.4
        counts = r.collect(prob, rng)
        assert np.max(abs(counts/r.TRIALS-prob)) < r.RADIUS
        v, residual = r.recover(counts)
        assert abs(residual-panel["fit_residual"]) < 1e-12
        for perturbed in (residual-2e-14, residual+2e-14):
            assert r.error_budget(perturbed) >= r.RADIUS+perturbed+1e-10
            assert r.error_budget(perturbed) == r.error_budget(panel["fit_residual"])
        h = r.N//2
        ratio = u[h, h]/v[h, h]
        z = ratio/abs(ratio)
        assert np.linalg.norm(u-z*v, 2) < panel["operator_error"] < 0.0017
        a = np.linalg.eigvals(u)
        b = np.linalg.eigvals(z*v)
        match = abs(np.angle(a[:, None]/b[None, :])) < panel["frequency_error"]
        assert np.all(match.sum(axis=0) == 1) and np.all(match.sum(axis=1) == 1)
        assert panel["last_endpoint_singular_value"] < 3e-9
        # The determinant is small even though all transmissions are nonzero.
        k = np.column_stack([np.linalg.matrix_power(u, j)[:, 0] for j in range(r.N)])
        p = abs(u[0, 0])**2
        logdet = r.N*(r.N-1)/4 * log(1-p)
        assert abs(np.linalg.slogdet(k)[1]-logdet) < 1e-5


def test_identifiability_controls():
    _, links = r.t.wiring()
    s, pos, _ = r.t.book(links, -1)
    u = r.native(s, pos)
    reference = r.banks(u)
    rephased = np.exp(0.37j*np.arange(r.N))[:, None]*u
    altered = r.banks(rephased)
    np.testing.assert_allclose(altered[0], reference[0], atol=1e-13, rtol=0)
    assert np.max(abs(altered[1]-reference[1])) > 0.1
    conjugated = r.banks(u.conj())
    np.testing.assert_allclose(conjugated[:, :, :r.N], reference[:, :, :r.N], atol=1e-13)
    assert np.max(abs(conjugated-reference)) > 0.5
    with pytest.raises(ValueError):
        r.recover(np.zeros_like(reference))
    with pytest.raises(ValueError):
        r.recover(r.collect(r.banks(np.eye(r.N)), np.random.default_rng(1)))
    with pytest.raises(ValueError):
        r.certificate(u, 0.001)


def test_directed_spectrum():
    _, links = r.t.wiring()
    for name, model in DATA["panels"].items():
        s, pos, _ = r.t.book(links, int(name))
        native = np.linalg.eigvals(r.native(s, pos))
        error = model["frequency_error"]
        relative = np.array(model["relative_phases"])
        assert relative[0] == 0 and len(relative) == r.N
        gaps = np.diff(np.r_[relative, 2*np.pi])
        assert gaps.min() > 2*error
        assert gaps[-1]-gaps[:-1].max()-4*error > 2.61
        np.testing.assert_allclose(np.sort(gaps), model["circular_spacings"],
                                   atol=1e-13, rtol=0)
        # Independently locate the first native line from its incoming gap.
        # Reconstruct the multipliers by their ratios, in the stated sign.
        differences = np.angle(native[None, :] / native[:, None]) % (2*np.pi)
        np.fill_diagonal(differences, np.inf)
        anchor = np.argmax(differences.min(axis=1))
        predicted = native[anchor]*np.exp(-1j*relative)
        distance = abs(np.angle(predicted[:, None]/native[None, :]))
        hits = distance < model["relative_phase_error"]
        assert np.all(hits.sum(axis=0) == 1) and np.all(hits.sum(axis=1) == 1)
        # Moving the branch cut or permuting modes leaves the answer fixed.
        for shift in (0.0, 1.1, 6*0.73):
            lifted = np.exp(-1j*shift)*native[::-1]
            direct = r.spectrum(lifted, error)
            reverse = r.spectrum(lifted.conj(), error)
            phases = np.array(direct["relative_phases"])
            assert max(abs(phases-relative)) < 2*error
            np.testing.assert_allclose(direct["circular_spacings"],
                                       reverse["circular_spacings"], atol=1e-13, rtol=0)
            reflected = np.array(reverse["relative_phases"])
            np.testing.assert_allclose(reflected, phases[-1]-phases[::-1],
                                       atol=1e-13, rtol=0)
            assert max(abs(reflected-phases)) > 0.25
    # The lines resolve individually here, but the widest gap can switch.
    near_tie = np.exp(-1j*np.array([0, .99, 2, 3, 4, 5, 6]))
    with pytest.raises(ValueError, match="widest"):
        r.spectrum(near_tie, .003)
