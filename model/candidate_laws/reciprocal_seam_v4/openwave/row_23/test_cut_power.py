"""Check the measured moments with unfiltered operators and the native turn."""

import json

import numpy as np
from scipy.linalg import expm, schur

from ...dynamics import Sector
from . import cut_power as c


def test_held_response_and_precision():
    data = json.loads(c.OUT.read_bytes())
    replay = c.report()
    for old, new in zip(
        [*data["inputs"], data["held"]],
        [*replay["inputs"], replay["held"]],
        strict=True,
    ):
        np.testing.assert_allclose(old["sign"], new["sign"], atol=2e-13, rtol=0)
        for a, b in zip(old["visits"], new["visits"], strict=True):
            assert a["sweeps"] == b["sweeps"]
            for key in ("changes", "kicked_yes"):
                np.testing.assert_allclose(a[key], b[key], atol=2e-13, rtol=0)
    for key in ("source_sha256", "manifest"):
        assert replay[key] == data[key]
    for key, value in data["temporal"].items():
        np.testing.assert_allclose(replay["temporal"][key], value, atol=2e-10, rtol=0)
    for key in replay.keys() - {
        "source_sha256",
        "manifest",
        "inputs",
        "held",
        "temporal",
    }:
        np.testing.assert_allclose(replay[key], data[key], atol=2e-10, rtol=0)
    paths = data["held"]
    z, tr, weighted, mean = c.calibrate(data["inputs"])
    assert abs(weighted[0] - mean[0] * tr) > 0.24
    np.testing.assert_allclose(
        c.powers(paths)[0] / paths["sign"], mean[0], atol=3e-10, rtol=0
    )
    response = c.response(paths)
    np.testing.assert_allclose(response, c.predict(weighted, z), atol=2e-11, rtol=0)
    assert min(abs(response[:, 0])) > 0.0013
    assert min(paths["sign"]) > 0.41
    assert c.upper_band(mean, 29 / 36) > 0.1893
    # A fixed unknown offset of the bypass phase rotates all calibrations.
    twist = np.exp(0.74j)
    np.testing.assert_allclose(
        c.predict(weighted * twist, z / twist), response, atol=2e-11, rtol=0
    )


def test_temporal_bands_against_independent_sweep_modes():
    data = json.loads(c.OUT.read_bytes())
    s, e = c.launch()
    f = c.guide.sweep(s)
    diag, u = schur(f, output="complex")
    lam = diag.diagonal()
    np.testing.assert_allclose(f @ u, u * lam, atol=1e-12)
    # These eigenmodes check the certificate. They are not detector inputs.
    weight = abs(u.conj().T @ (e[:, None] * u)) ** 2
    omega = np.angle(lam[None, :] * lam[:, None].conj())
    power = 4 * np.sin(omega / 2) ** 2 * weight / len(e)
    d = np.array(data["mean_power"])
    np.testing.assert_allclose(power.sum(), d[0], atol=1e-10, rtol=0)
    p = (1 + (np.exp(1j * data["held_angle"]) * lam).real) / (2 * len(e))
    coeff = (p[None, :] - p[:, None]) * weight
    joint = [(np.sin(n * omega) * coeff).sum() for n in c.AGES]
    np.testing.assert_allclose(
        joint, c.response(data["held"])[:, 0], atol=5e-12, rtol=0
    )
    result = data["temporal"]
    assert np.sum(abs(coeff * np.sin(omega))) < result["signed_variation_upper"]
    assert result["signed_spread_lower"] > 0.02056
    assert result["response_separation_lower"] > 0.663
    assert result["power_between_005_and_acos_04_lower"] > 0.0133
    assert result["power_above_acos_minus_06_lower"] > 0.0374
    # Recompute the two polynomial tests without a power-basis conversion.
    x = np.cos(omega)
    for k, test, sel, top in (
        (
            "power_between_005_and_acos_04_lower",
            (x + 2 / 3) ** 2 * (x - 0.4),
            (x > 0.4) & (abs(omega) > 0.05),
            5 / 3,
        ),
        (
            "power_above_acos_minus_06_lower",
            (x - 0.45) ** 2 * (-x - 0.6),
            x < -0.6,
            0.841,
        ),
    ):
        deduction = 0.05**2 * e.var() if top > 1 else 0
        predicted = ((power * test).sum() / top - deduction) / power.sum()
        assert result[k] < predicted < power[sel].sum() / power.sum()
        np.testing.assert_allclose(
            c.bands(d, joint, 0)[k], predicted, atol=1e-10, rtol=0
        )


def test_full_flux_commutators_and_blind_mixture():
    s, e = c.launch()
    f = c.guide.sweep(s)
    data = json.loads(c.OUT.read_bytes())
    z = np.exp(1j * data["held_angle"])
    branches = c.branches(f, z)
    rho = branches @ branches.conj().transpose(0, 2, 1)
    np.testing.assert_allclose(rho.sum(axis=0), np.eye(len(e)) / len(e), atol=1e-14)
    np.testing.assert_allclose(f @ rho @ f.conj().T, rho, atol=1e-14)
    for n, predicted, power in zip(
        c.AGES, c.response(data["held"]), c.powers(data["held"]), strict=True
    ):
        u = np.linalg.matrix_power(f, n)
        e_n = u.conj().T @ (e[:, None] * u)
        response = 1j * (e_n * e - e[:, None] * e_n)
        op = e_n - np.diag(e)
        for measured, matrix in [(predicted, response), (power, op @ op)]:
            exact = np.einsum("bij,ji->b", rho, matrix)
            np.testing.assert_allclose(exact, measured, atol=4e-12, rtol=0)
        assert abs(response.trace()) < 1e-12
    # Equal sharp launches and bypassing coherence lost. Every subsequent
    # unitary kick leaves both normalized sign outputs tracial.
    for pulse in (0.12, -1.7):
        u = f @ np.diag(np.exp(1j * pulse * e))
        np.testing.assert_allclose(
            u @ rho.sum(axis=0) @ u.conj().T, rho.sum(axis=0), atol=1e-14
        )


def test_per_edge_identity_and_first_mismatch():
    s, _ = c.launch()
    f = c.guide.sweep(s)
    prefix = np.eye(len(f), dtype=complex)
    total = np.zeros_like(f)
    fields = np.array(s.fluxes).T
    for layer in s.layers:
        for j in layer:
            e = fields[j]
            jump = e[s.swaps[j]] - e
            h = np.hypot(np.pi / 4, ((e + jump) ** 2 - e**2) / 216)
            local = (jump * np.pi / 4 * np.sin(h) / h) ** 2
            assert np.min(local[jump != 0]) > 0.499
            pullback = prefix.conj().T @ (local[:, None] * prefix)
            comm = f * e - e[:, None] * f
            np.testing.assert_allclose(comm.conj().T @ comm, pullback, atol=1e-13)
            total += pullback
        prefix = expm(-1j * s._generator(layer)) @ prefix
    assert np.linalg.eigvalsh(total)[0] > 0.499

    # Real upper motion in a completely neutral sector on the same tree.
    labels = dict.fromkeys(s.owners, 0)
    labels[c.guide.pd.k.PATH[0]] = 4
    quiet = Sector(s.edges, labels, [0] * len(s.edges))
    assert not np.any(quiet.fluxes)
    assert abs(abs(c.guide.sweep(quiet)[0, 0]) ** 2 - 0.5) < 1e-12
