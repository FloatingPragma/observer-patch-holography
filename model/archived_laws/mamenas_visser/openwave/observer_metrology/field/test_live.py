"""Independent joint-register checks of the branched photon source and far readers."""

from itertools import product
import json

import numpy as np

from . import live


def act(ket, u, site):
    return np.moveaxis(np.tensordot(u, ket, axes=(1, site)), 0, site)


def reduced(ket, sites):
    order = list(sites) + [i for i in range(ket.ndim) if i not in sites]
    matrix = ket.transpose(order).reshape(3 ** len(sites), -1)
    return matrix @ matrix.conj().T


def prepare():
    row = next(
        row
        for row in json.loads(live.SOURCE.read_bytes())["cells"]
        if row["level"] == 12 and row["cell"] == 1354180
    )
    ports = (1, 5, 4, 3, 8)
    x, y, z, _ = live.frame(row, ports)
    _, gates = live.turns(ports)
    return x, y, z, gates


def test_five_register_live_probability_and_blind_joint():
    x, y, z, gates = prepare()
    source = live.normalized(z + 0.125 * (0.6 * x + 0.8 * y))
    hosts = (live.normalized(z + x), live.normalized(z + y))
    incident = [source, hosts[0], hosts[0], hosts[1], hosts[1]]
    ket = incident[0]
    for v in incident[1:]:
        ket = np.multiply.outer(ket, v)
    table = np.zeros((2,) * 6)
    projectors = [[live.ray(h), np.eye(3) - live.ray(h)] for h in hosts]
    for word in product((0, 1), repeat=4):
        out, weight = ket, 1.0
        for choice, (a, b), u in zip(word, live.CONTACTS, gates, strict=True):
            sa, sb = reduced(out, (a,)), reduced(out, (b,))
            assert np.isclose(np.trace(sa @ sa), 1) and np.isclose(np.trace(sb @ sb), 1)
            negative = (1 - np.trace(sa @ sb).real) / 2
            weight *= negative if choice else 1 - negative
            if choice:
                out = act(act(out, u, a), u, b)
        far = reduced(out, (2, 3))
        for i, j in product((0, 1), repeat=2):
            table[(*word, i, j)] = (
                weight
                * np.trace(far @ np.kron(projectors[0][i], projectors[1][j])).real
            )
    assert np.allclose(table, live.drive_law(source, hosts, gates), atol=2e-15)


def test_finite_amplitudes_recover_actual_linear_response():
    x, y, z, gates = prepare()
    for hosts in ((z, z), (live.normalized(z + x), live.normalized(z + y))):

        def far(t, v):
            p = live.drive_law(live.normalized(z + t * v), hosts, gates)
            return np.array([p[..., 1, :].sum(), p[..., :, 1].sum()])

        for direction in (x, y, 0.6 * x + 0.8 * y):
            probes = {
                ("v", t): far(t, direction) for t in (-1 / 4, -1 / 8, 1 / 8, 1 / 4)
            }
            derivative = (far(1e-5, direction) - far(-1e-5, direction)) / (2e-5)
            assert np.allclose(live.signed_gain(probes, "v"), derivative, atol=3e-10)
        for t in (0.125, 0.25):
            p = live.drive_law(live.normalized(z + t * x), (z, z), gates)
            first_negative = 1 - p[0, 0].sum()
            q = t * t / (2 * (1 + t * t))
            assert np.isclose(first_negative, 1 - (1 - q) ** 2)
            assert first_negative <= 2 * q


def test_compensated_four_register_phase_and_true_exchange():
    x, _, z, gates = prepare()
    for phase in ("0", "90", "180", "270"):
        ket = (
            np.kron(x, z) + np.exp(1j * np.deg2rad(int(phase))) * np.kron(z, x)
        ) / np.sqrt(2)
        start = np.kron(ket, np.kron(z, z)).reshape((3,) * 4)
        for b, c in product((0, 1), repeat=2):
            u, v = gates[2] if b else np.eye(3), gates[3] if c else np.eye(3)
            out = start
            for site, g in enumerate((u, v, u, v)):
                out = act(out, g, site)
            uv = np.kron(u, v)
            for routed in (False, True):
                delivered = out.transpose(2, 3, 0, 1) if routed else out
                rho = uv.conj().T @ reduced(delivered, (2, 3)) @ uv
                expected = (
                    live.phase_source(x, z, phase)
                    if routed
                    else live.ray(np.kron(z, z))
                )
                assert np.allclose(rho, expected, atol=2e-14)
        target = (live.ray(x) + live.ray(z)) / 2
        assert np.allclose(reduced(start, (0,)), target) and np.allclose(
            reduced(start, (1,)), target
        )


def test_held_records_close_rank_and_resolve_quantum_control():
    receipt = json.loads((live.HERE / "live_results.json").read_bytes())
    assert receipt["bounded_function_upper"] <= receipt["budget"]
    for row in receipt["levels"]:
        for lab in row["labs"]:
            biased = lab["biased"]
            assert biased["determinant_interval"][0] > 0
            assert (
                max(map(abs, biased["held_residual"])) <= biased["held_residual_radius"]
            )
            for arm in ("biased", "homogeneous", "pinch"):
                assert lab[arm]["largest_early_rate"] == 0
                assert (
                    lab[arm]["max_abs_clamp_forecast_error"]
                    < lab[arm]["clamp_error_radius"]
                )
            for arm in ("homogeneous", "pinch"):
                assert (
                    np.max(np.abs(lab[arm]["far_by_drive"])) < lab[arm]["entry_radius"]
                )
            fits = lab["phase"]["contrasts"]
            for a in ("near", "coherent_far"):
                assert (
                    fits[a]["cosine_contrast"] == 1 and fits[a]["sine_contrast"] == -1
                )
                assert fits[a]["ZZ_at_zero"] == -1
            for a in ("native_far", "measured_then_exchanged"):
                assert (
                    max(abs(fits[a][k]) for k in ("cosine_contrast", "sine_contrast"))
                    < 2 * live.RADIUS
                )
            assert (
                fits["native_far"]["ZZ_at_zero"] == 1
                and fits["measured_then_exchanged"]["ZZ_at_zero"] == -1
            )
