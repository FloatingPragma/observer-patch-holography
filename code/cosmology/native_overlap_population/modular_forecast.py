"""Forward the complete native head record, including its modular contrast.

Input and terminal rail tomography are separate complete instruments on fresh
preparations. Arrival labels partition the ordinary detector outcomes; they
are never interpreted as new geographic locations of the stationary heads.
"""

import argparse
from hashlib import sha256
import json
from math import ceil, exp, expm1, factorial, log1p, log2
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

from matched_einstein_limit.source_implication.directional_stress import bridge
from matched_einstein_limit.source_implication.full_algebra import station
from matched_einstein_limit.source_implication.shared_radar.measure import preparations
from model.experiments.interval_echo_einstein_station.collar_pairing.phase_geometry import (
    measure as phase,
)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
STOCKS = ("equilibrium", "ordinary", "pairing")
PAULI = np.array([np.kron(a, b) for a in phase.AXES for b in phase.AXES])


def calibration(q):
    detectors = phase.rail_analyzers(q)
    response = np.array(
        [
            [np.trace(d @ phase.transfer(q, 8, p / 4)).real for p in PAULI]
            for d in detectors
        ]
    )
    np.testing.assert_allclose(response.T @ response, np.eye(16), atol=5e-13, rtol=0)
    return detectors, response


def record_tables(rho, q):
    """All four outcomes at each of nine two-rail settings, unnormalized by parity/tag."""
    rail = phase.transfer(q, 8, rho)
    detectors = phase.rail_analyzers(q)
    rows = []
    for a in (1, 2, 3):
        for b in (1, 2, 3):
            values = []
            for sa, sb in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                effect = (
                    detectors[0]
                    + sa * detectors[4 * a]
                    + sb * detectors[b]
                    + sa * sb * detectors[4 * a + b]
                ) / 4
                values.append(float(np.trace(effect @ rail).real))
            assert min(values) >= -5e-14
            assert abs(sum(values) - np.trace(rho).real) < 5e-13
            rows.append(values)
    return np.array(rows)


def record_moments(tables):
    """Unconditional parity/tag moments from complete public outcome counters."""
    m = np.zeros(16)
    m[0] = sum(tables[0])
    signs = np.array([1, 1, -1, -1])
    for a in (1, 2, 3):
        m[4 * a] = tables[3 * (a - 1)] @ signs
    signs = np.array([1, -1, 1, -1])
    for b in (1, 2, 3):
        m[b] = tables[b - 1] @ signs
    signs = np.array([1, -1, -1, 1])
    for a in (1, 2, 3):
        for b in (1, 2, 3):
            m[4 * a + b] = tables[3 * (a - 1) + b - 1] @ signs
    return m


def decode(tables, response):
    """The reader uses the outcome tables and fixed calibration only."""
    source_moments = response.T @ record_moments(tables)
    return np.einsum("i,ijk->jk", source_moments, PAULI) / 4


def taylor_check(h, initial, reference):
    """Independent scaled Taylor check with a stated floating-arithmetic bound.

    H and the integer phase shift are exactly dyadic. Each sparse dot has at
    most s real products per component. The gamma budget below exceeds the
    products, additions, term divisions and summation paths in one24-term
    step; absolute underflow is included. Exact propagators are unitary, so
    local errors accumulate as (1+e)^N rather than exp(4||H||).
    """
    shift = int(np.median(h.diagonal()))
    centered = (h - shift * sparse.eye(h.shape[0], format="csr")).tocsr()
    bound = float(abs(centered).sum(axis=1).max())
    n = max(2, 2 ** ceil(log2(max(1, 4 * bound))))
    dt, degree = 4 / n, 24
    s = int(np.diff(centered.indptr).max())
    x = bound * dt
    roundings = 4 * (degree + 1) * (s + 2)
    unit = 2.0**-53
    gamma = roundings * unit / (1 - roundings * unit)
    tail = exp(x) * x ** (degree + 1) / factorial(degree + 1)
    local_error = (
        tail
        + gamma * exp(x)
        + roundings * h.shape[0] * initial.shape[1] * np.finfo(float).tiny
    )
    relative = expm1(n * log1p(local_error))
    # Frobenius norm of four orthogonal launch columns is2.
    absolute = 4 * relative + 64 * unit
    y = initial.copy()
    errors = [float(np.linalg.norm(y - reference[0]))]
    for step in range(1, n + 1):
        term = y.copy()
        total = y.copy()
        for k in range(1, degree + 1):
            term = ((-1j * dt) / k) * (centered @ term)
            total = total + term
        y = total
        if step in (n // 2, n):
            # Any single scalar phase leaves this complete Kraus instrument
            # unchanged. Normalize a finite complex scalar rather than rely
            # on a transcendental library phase for the error certificate.
            overlap = np.vdot(y, reference[len(errors)])
            assert abs(overlap) > 3.9
            full = (overlap / abs(overlap)) * y
            errors.append(float(np.linalg.norm(full - reference[len(errors)])))
    assert max(errors) < absolute
    return {
        "integer_energy_shift": shift,
        "centered_absolute_row_sum": bound,
        "steps": n,
        "degree": degree,
        "maximum_sparse_dot_length": s,
        "arithmetic_assumptions": "IEEE binary64 round-to-nearest, relative error<=2^-53 for normal real operations, no overflow; absolute subnormal errors included in the gamma budget.",
        "per_step_operator_error_bound": local_error,
        "four_column_Frobenius_error_bound": absolute,
        "independent_expm_vs_Taylor_Frobenius_discrepancies": errors,
        "phase_convention": "One scalar phase per declared reversal block is irrelevant to every retained instrument output; discrepancies align this phase and include normalization/complex-multiplication roundoff.",
        "expm_four_column_error_bound": absolute + max(errors),
    }


def marginal_replacement(rho):
    """Keep every parity weight and both one-head marginals; discard joint correlations."""
    blocks = []
    for block in rho:
        p = np.trace(block).real
        left = np.trace(block.reshape(2, 2, 2, 2), axis1=1, axis2=3)
        right = np.trace(block.reshape(2, 2, 2, 2), axis1=0, axis2=2)
        blocks.append(np.kron(left, right) / p)
    return np.array(blocks)


def native_channels():
    board = bridge.native.iso.pairing.formation.federation(1)
    route = bridge.native.iso.pairing.formation.region(board)
    start = int(route[0])
    channels = {}
    diagnostics = {}
    initial = np.zeros((4 * board.n, 4), complex)
    initial[4 * start : 4 * start + 4] = np.eye(4)
    for q in (-1, 1):
        blocks = []
        for odd in (False, True):
            # This is exactly the stress worker's native exchange-unit generator.
            h = bridge.native.generator(board, route, q, odd).astype(float) / 2
            wave = expm_multiply(
                -1j * h,
                initial,
                start=0,
                stop=4,
                num=3,
                traceA=-1j * h.diagonal().sum(),
            )
            a = wave.reshape(3, board.n, 4, 4)
            errors = []
            for value in a:
                total = np.einsum("pji,pjk->ik", value.conj(), value)
                errors.append(float(np.linalg.norm(total - np.eye(4))))
            assert max(errors) < 2e-11
            blocks.append(a)
            validation = taylor_check(h, initial, wave)
            diagnostics[f"{q}/{int(odd)}"] = {
                "complete_instrument_HS_error": errors,
                "independent_Taylor_validation": validation,
            }
        channels[str(q)] = np.stack(blocks, axis=1)
    groups = {
        "return": [start],
        "other_surveyed": [int(x) for x in route if int(x) != start],
        "outside_survey": [p for p in range(board.n) if p not in route],
    }
    assert sum(map(len, groups.values())) == board.n
    return channels, groups, diagnostics, list(map(int, route)), board.n


def apply_channel(channel, rho, group):
    a = channel[:, group]
    return np.einsum("bpij,bjk,bplk->bil", a, rho, a.conj())


def supported_log(blocks):
    """No positive reference eigenvalue is dropped or regularized."""
    logs, ranks, minima = [], [], []
    for block in blocks:
        if not np.count_nonzero(block):
            logs.append(np.zeros_like(block))
            ranks.append(0)
            continue
        eigen, axes = np.linalg.eigh(block)
        assert eigen.min() > 0, "A nonempty reference block needs a support certificate"
        logs.append((axes * np.log(eigen)) @ axes.conj().T)
        ranks.append(4)
        minima.append(float(eigen.min()))
    return np.array(logs), ranks, min(minima)


def entropy(blocks):
    logs, _, _ = supported_log(blocks)
    return -float(np.einsum("bij,bji->", blocks, logs).real)


def output_first_law(channels, groups, kernel_delta):
    """Calibrate the output reference, then test the actual entropy first law.

    The transported directions preserve the original input radar volume.
    No fixed-output-volume property is inferred without another survey.
    """
    source = bridge.tangents()
    x = source.pop("reference")
    minimum_input = float(np.linalg.eigvalsh(x).min())
    largest_direction = max(
        float(abs(np.linalg.eigvalsh(d)).max()) for d in source.values()
    )
    # Source admissibility fixes these doses before output slopes are inspected.
    exponent = ceil(log2(256 * largest_direction / minimum_input))
    doses = (2.0**-exponent, 2.0 ** (-exponent - 1))
    recipes = {}
    for name, direction in source.items():
        recipes[name] = {}
        for dose in doses:
            endpoints = [x + sign * dose * direction for sign in (-1, 1)]
            rec = [station.preparation(rho) for rho in endpoints]
            assert min(min(r["min_kept"], r["min_dephased"]) for r in rec) >= -1e-12
            recipes[name][str(dose)] = rec
    result = {}
    for q in (-1, 1):
        _, response = calibration(q)
        by_time = {}
        for ti, appointment in enumerate((0, 2, 4)):
            channel = channels[str(q)][ti]
            fresh_reference_tables = {}
            decoded_reference_groups = []
            for tag, owners in groups.items():
                native = apply_channel(channel, x, owners)
                tables = np.array([record_tables(block, q) for block in native])
                fresh_reference_tables[tag] = tables.tolist()
                decoded_reference_groups.append(
                    np.array([decode(t, response) for t in tables])
                )
            reference_groups = np.array(decoded_reference_groups)
            by_view = {}
            for view in ("heads_only", "joint_three_tag_heads"):
                reference = (
                    reference_groups.sum(axis=0)
                    if view == "heads_only"
                    else reference_groups.reshape(-1, 4, 4)
                )
                logref, ranks, smallest = supported_log(reference)
                kref = -logref
                channel_error = (2 + kernel_delta) * kernel_delta
                assert channel_error < smallest
                log_error = channel_error / (smallest - channel_error)
                k_norm = max(
                    float(max(abs(np.linalg.eigvalsh(block)))) for block in kref
                )
                per_direction = {}
                for name, direction in source.items():
                    derivative_groups = np.array(
                        [
                            apply_channel(channel, direction, owners)
                            for owners in groups.values()
                        ]
                    )
                    derivative = (
                        derivative_groups.sum(axis=0)
                        if view == "heads_only"
                        else derivative_groups.reshape(-1, 4, 4)
                    )
                    target = float(np.einsum("bij,bji->", kref, derivative).real)
                    direction_norm = float(abs(np.linalg.eigvalsh(direction)).sum())
                    slope_kernel_error = direction_norm * (
                        log_error + (k_norm + log_error) * channel_error
                    )
                    fixed_log, _, _ = supported_log(x)
                    fixed_target = float(
                        np.einsum(
                            "bij,bji->", -fixed_log, derivative_groups.sum(axis=0)
                        ).real
                    )
                    finite = []
                    for dose in doses:
                        decoded_inputs, endpoint_tables = [], []
                        for sign in (-1, 1):
                            raw = x + sign * dose * direction
                            tables = np.array(
                                [record_tables(block, q) for block in raw]
                            )
                            decoded_inputs.append(
                                np.array([decode(t, response) for t in tables])
                            )
                            endpoint_tables.append(tables.tolist())
                        input_derivative = (decoded_inputs[1] - decoded_inputs[0]) / (
                            2 * dose
                        )
                        forecast_groups = np.array(
                            [
                                apply_channel(channel, input_derivative, owners)
                                for owners in groups.values()
                            ]
                        )
                        forecast_derivative = (
                            forecast_groups.sum(axis=0)
                            if view == "heads_only"
                            else forecast_groups.reshape(-1, 4, 4)
                        )
                        forecast = float(
                            np.einsum("bij,bji->", kref, forecast_derivative).real
                        )
                        endpoints, terminal_tables = [], []
                        for sign in (-1, 1):
                            blocks = []
                            tables_by_group = {}
                            for tag, owners in groups.items():
                                raw = apply_channel(
                                    channel, x + sign * dose * direction, owners
                                )
                                tables = np.array(
                                    [record_tables(block, q) for block in raw]
                                )
                                tables_by_group[tag] = tables.tolist()
                                blocks.append(
                                    np.array([decode(t, response) for t in tables])
                                )
                            blocks = np.array(blocks)
                            endpoints.append(
                                blocks.sum(axis=0)
                                if view == "heads_only"
                                else blocks.reshape(-1, 4, 4)
                            )
                            terminal_tables.append(tables_by_group)
                        measured_derivative = (endpoints[1] - endpoints[0]) / (2 * dose)
                        measured_modular = float(
                            np.einsum("bij,bji->", kref, measured_derivative).real
                        )
                        entropy_difference = (
                            entropy(endpoints[1]) - entropy(endpoints[0])
                        ) / (2 * dose)
                        third = 0.0
                        relative_bound = 0.0
                        for a, b, rank in zip(
                            reference, derivative, ranks, strict=True
                        ):
                            if not rank:
                                assert not np.count_nonzero(b)
                                continue
                            norm = float(max(abs(np.linalg.eigvalsh(b))))
                            # lambda_min is concave on this affine Hermitian
                            # path, so both endpoints certify its whole interval.
                            margin = min(
                                float(np.linalg.eigvalsh(a + dose * b).min()),
                                float(np.linalg.eigvalsh(a - dose * b).min()),
                            )
                            assert margin > 0
                            third += 4 * norm**3 / margin**2
                            relative_bound += dose**2 * 4 * norm**2 / (2 * margin)
                        error_bound = dose**2 * third / 6
                        slope_roundoff = (
                            1024 * np.finfo(float).eps * max(1, k_norm) / dose
                        )
                        assert (
                            abs(entropy_difference - target)
                            <= error_bound + slope_roundoff
                        )
                        assert abs(forecast - measured_modular) < slope_roundoff
                        finite_identities = []
                        for sign, endpoint in zip((-1, 1), endpoints, strict=True):
                            lp, _, _ = supported_log(endpoint)
                            relative = float(
                                np.einsum("bij,bji->", endpoint, lp - logref).real
                            )
                            modular_delta = float(
                                np.einsum("bij,bji->", kref, endpoint - reference).real
                            )
                            entropy_delta = entropy(endpoint) - entropy(reference)
                            trace_delta = float(
                                np.trace(
                                    endpoint - reference, axis1=1, axis2=2
                                ).real.sum()
                            )
                            deficit = relative - trace_delta
                            assert abs(entropy_delta - modular_delta + relative) < 3e-12
                            assert -3e-12 <= deficit <= relative_bound + 3e-12
                            finite_identities.append(
                                {
                                    "sign": sign,
                                    "entropy_delta": entropy_delta,
                                    "modular_delta_at_output_reference": modular_delta,
                                    "relative_entropy": relative,
                                    "trace_roundoff_delta": trace_delta,
                                    "generalized_relative_entropy": deficit,
                                    "generalized_relative_entropy_upper_bound": relative_bound,
                                }
                            )
                        finite.append(
                            {
                                "dose": dose,
                                "forecast_output_reference_entropy_slope": forecast,
                                "terminal_output_reference_modular_slope": measured_modular,
                                "central_entropy_slope": entropy_difference,
                                "central_difference_analytic_error_bound": error_bound,
                                "numerical_slope_allowance": slope_roundoff,
                                "finite_entropy_identities": finite_identities,
                                "fresh_input_endpoint_tables": endpoint_tables,
                                "complete_terminal_endpoint_tables": terminal_tables,
                            }
                        )
                    dp = np.trace(derivative_groups, axis1=2, axis2=3).real.sum(axis=1)
                    p = np.trace(reference_groups, axis1=2, axis2=3).real.sum(axis=1)
                    shannon = float(
                        -sum(d * np.log(v) for d, v in zip(dp, p, strict=True) if v > 0)
                    )
                    per_direction[name] = {
                        "output_reference_entropy_slope": target,
                        "propagation_and_reference_log_error_bound_nats": slope_kernel_error,
                        "fixed_input_K_slope_for_comparison": fixed_target,
                        "sum_trace_derivative_roundoff": float(dp.sum()),
                        "joint_tag_Shannon_slope": shannon,
                        "joint_conditional_head_contribution": target - shannon
                        if view != "heads_only"
                        else None,
                        "finite_comparisons": finite,
                    }
                by_view[view] = {
                    "reference_support_ranks": ranks,
                    "smallest_positive_reference_eigenvalue": smallest,
                    "propagation_reference_operator_error_bound": channel_error,
                    "reference_log_error_bound": log_error,
                    "source_directions": per_direction,
                    "support": "Only exactly zero blocks are omitted from the logarithm; no positive eigenvalue is clipped or regularized.",
                }
            by_time[str(appointment)] = {
                "fresh_complete_reference_tables": fresh_reference_tables,
                "views": by_view,
            }
        result[str(q)] = by_time
    return {
        "source": "The exact original input-volume-compensated tangents from directional_stress.bridge.tangents(), including the measured right-coin rotation.",
        "preparation_dose_rule": "Largest dyadic h satisfying256*h*max_input_direction_norm/minimum_input_reference_eigenvalue<=1; compare h and h/2.",
        "preparation_doses": list(doses),
        "reference": "Each appointment calibrates its own evolved reference on fresh preparations before reading the held direction.",
        "algebras": "heads_only traces every ordinary outcome without postselection; joint_three_tag_heads retains return/other-survey/complement with within-tag addresses unread. These are two different declared registers.",
        "output_volume": "The transported tangents preserve the original input radar volume only. Fixed-output-volume stationarity requires another independent output survey and compensation; it does not follow from this entropy test.",
        "reference_error_rule": "On a certified common support, reference operator error delta smaller than its least positive eigenvalue m changes -log(reference) by at most delta/(m-delta). Add this calibration term, input/terminal moment error, propagation error and finite-difference remainder. Rare joint tags are retained and require their own reference precision.",
        "preparation_endpoint_recipes": recipes,
        "records": result,
    }


def evaluate(channels, groups, diagnostics, route, ports):
    states = {name: preparations()[name] for name in STOCKS}
    x = states["equilibrium"]
    eigen, axes = np.linalg.eigh(x)
    k = (axes * (-np.log(eigen))[:, None, :]) @ axes.conj().transpose(0, 2, 1)
    recipes = {name: station.preparation(rho) for name, rho in states.items()}
    assert (
        min(min(r["min_kept"], r["min_dephased"]) for r in recipes.values()) >= -1e-12
    )
    assert max(r["max_error"] for r in recipes.values()) < 2e-12
    results = {}
    tables_all = {}
    for q in (-1, 1):
        _, response = calibration(q)
        inputs = {}
        input_tables = {}
        for name, rho in states.items():
            input_tables[name] = [record_tables(block, q) for block in rho]
            inputs[name] = np.array([decode(t, response) for t in input_tables[name]])
            np.testing.assert_allclose(inputs[name], rho, atol=8e-13, rtol=0)
        by_time = {}
        output_tables = {}
        for tix, appointment in enumerate((0, 2, 4)):
            channel = channels[str(q)][tix]
            by_stock = {}
            all_tables = {}
            for name, rho in states.items():
                by_group = {}
                group_tables = {}
                for tag, group in groups.items():
                    predicted = apply_channel(channel, inputs[name], group)
                    # Terminal readout probabilities derive from the un-decoded native preparation.
                    terminal = apply_channel(channel, rho, group)
                    tables = np.array([record_tables(block, q) for block in terminal])
                    decoded = np.array([decode(tab, response) for tab in tables])
                    np.testing.assert_allclose(predicted, decoded, atol=3e-12, rtol=0)
                    p = float(np.trace(terminal, axis1=1, axis2=2).real.sum())
                    value = float(np.einsum("bij,bji->", k, decoded).real)
                    forecast = float(np.einsum("bij,bji->", k, predicted).real)
                    a = channel[:, group]
                    pullback = np.einsum("bpji,bjk,bpkl->bil", a.conj(), k, a)
                    coefficients = np.einsum("bij,lji->bl", pullback, PAULI).real / 4
                    dual = (response @ coefficients.T).T
                    input_moments = np.array(
                        [record_moments(tab) for tab in input_tables[name]]
                    )
                    counter_forecast = float(np.sum(dual * input_moments))
                    assert abs(counter_forecast - forecast) < 3e-12
                    naive = apply_channel(
                        channel, marginal_replacement(inputs[name]), group
                    )
                    naive_value = float(np.einsum("bij,bji->", k, naive).real)
                    by_group[tag] = {
                        "complete_tag_probability": p,
                        "forecast_original_K_reading_nats": forecast,
                        "direct_public_counter_forecast_nats": counter_forecast,
                        "public_counter_dual_weights": dual.tolist(),
                        "joint_moment_uniform_error_to_forecast_error": float(
                            abs(dual).sum()
                        ),
                        "terminal_native_tomography_K_reading_nats": value,
                        "marginals_only_forecast_nats": naive_value,
                        "forecast_HS_error": float(np.linalg.norm(predicted - decoded)),
                    }
                    group_tables[tag] = tables.tolist()
                assert (
                    abs(
                        sum(v["complete_tag_probability"] for v in by_group.values())
                        - 1
                    )
                    < 3e-11
                )
                by_stock[name] = by_group
                all_tables[name] = group_tables
            for name in ("ordinary", "pairing"):
                for tag in groups:
                    by_stock[name][tag]["K_contrast_from_equilibrium_nats"] = (
                        by_stock[name][tag]["terminal_native_tomography_K_reading_nats"]
                        - by_stock["equilibrium"][tag][
                            "terminal_native_tomography_K_reading_nats"
                        ]
                    )
            by_time[str(appointment)] = by_stock
            output_tables[str(appointment)] = all_tables
        results[str(q)] = by_time
        tables_all[str(q)] = {
            "fresh_input_tomography": {
                name: np.array(t).tolist() for name, t in input_tables.items()
            },
            "independent_terminal_tomography": output_tables,
        }
    op_norm = float(-np.log(eigen.min()))
    delta = max(
        v["independent_Taylor_validation"]["expm_four_column_error_bound"]
        for v in diagnostics.values()
    )
    return {
        "native_source_route": route,
        "ports": ports,
        "preparation_recipes": recipes,
        "complete_instrument_diagnostics": diagnostics,
        "readout_calibration": {
            str(q): {
                "moment_singular_values": np.linalg.svd(
                    calibration(q)[1], compute_uv=False
                ).tolist()
            }
            for q in (-1, 1)
        },
        "K_operator_norm": op_norm,
        "kernel_only_K_reading_error_bound_nats": op_norm * (2 + delta) * delta,
        "evolved_reference_first_law": output_first_law(channels, groups, delta),
        "input_moment_error_to_K_error_coefficient": 8 * op_norm,
        "finite_uncertainty": "If every unconditional input Pauli moment (including parity weights) has simultaneous error<=epsilon, the summed two-block trace-norm error is<=8epsilon. A complete channel contracts that error; the K forecast error is<=8||K||epsilon plus kernel error. For a contrast, errors of both stocks add. No division by an accepted tag probability is used.",
        "forecasts": results,
        "complete_computed_outcome_probabilities": tables_all,
        "interpretation": "Forward prediction of the original fixed two-head K observable from independently measured joint preparation records and a native ordinary/head channel. Conditional arrival labels are detector tags, not source coordinates. K is not identified with conserved gravitational stress.",
        "source_positions": "The two original head addresses remain the source addresses. A regional population needs each prepared pair\u2019s formation address and quantum preparation/interaction genealogy; a final one-point baryonic map supplies neither.",
        "timing": "Known source stocks and known native apparatus; retrospective finite instrument computation, without physical acquisition or prospective galaxy validation.",
    }


def fingerprints():
    paths = [
        Path(__file__),
        HERE / "DESIGN.md",
        Path(bridge.__file__),
        Path(bridge.native.__file__),
        Path(bridge.native.iso.ranging.__file__),
        Path(phase.__file__),
        Path(station.__file__),
        Path(station.__file__).with_name("results.json"),
        ROOT / "code/matched_einstein_limit/source_implication/shared_radar/measure.py",
        Path(phase.__file__).with_name("remote.py"),
        Path(bridge.native.iso.ranging.formation.__file__),
        Path(bridge.native.iso.ranging.formation.emission.__file__),
        Path(bridge.native.iso.ranging.formation.emission.LAW.__file__),
        ROOT / "model/executable_model/carrier.py",
        Path(bridge.__file__).parent.parent / "signed_transfers.json",
        Path(bridge.action.__file__),
    ]
    return {str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in paths}


def verify(a, b, path="result"):
    if isinstance(a, dict):
        assert a.keys() == b.keys(), path
        for key in a:
            verify(a[key], b[key], f"{path}/{key}")
    elif isinstance(a, list):
        assert len(a) == len(b), path
        for i, (x, y) in enumerate(zip(a, b, strict=True)):
            verify(x, y, f"{path}/{i}")
    elif isinstance(a, float):
        assert np.isclose(a, b, atol=5e-11, rtol=5e-11), (path, a, b)
    else:
        assert a == b, (path, a, b)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    archive = HERE / "modular_channels.npz"
    receipt = HERE / "modular_results.json"
    if args.write:
        channels, groups, diag, route, ports = native_channels()
        np.savez_compressed(archive, **channels)
        out = evaluate(channels, groups, diag, route, ports)
        out["groups"] = groups
        out["sha256"] = fingerprints()
        out["channels_sha256"] = sha256(archive.read_bytes()).hexdigest()
        receipt.write_text(json.dumps(out, indent=2) + "\n")
    else:
        old = json.loads(receipt.read_text())
        assert old["sha256"] == fingerprints(), (
            "Bound source changed; explicit regeneration required"
        )
        assert old["channels_sha256"] == sha256(archive.read_bytes()).hexdigest()
        with np.load(archive) as z:
            out = evaluate(
                dict(z),
                old["groups"],
                old["complete_instrument_diagnostics"],
                old["native_source_route"],
                old["ports"],
            )
        for key in out:
            verify(out[key], old[key], key)
    print(
        "Native forward joint-record forecast verified on both parity sectors, both probes, all three stocks, all arrival/quiet tags and appointments0,2,4."
    )
    for q in ("-1", "1"):
        row = out["forecasts"][q]["4"]
        print(
            "Probe",
            q,
            "full K contrasts at appointment4:",
            {
                name: sum(
                    r["K_contrast_from_equilibrium_nats"] for r in row[name].values()
                )
                for name in ("ordinary", "pairing")
            },
        )


if __name__ == "__main__":
    main()
