"""Registered compact-cell exchange spectroscopy and two-mouth electroweak comparisons."""


import argparse
import json
from pathlib import Path

from model.candidate_laws.reciprocal_seam_history.inputs import tile_bytes

import numpy as np
from scipy.linalg import expm

from ...openwave.row_01.collider_field import fixtures
from ...openwave.row_26.level13_material_probe import graph, exchange

HERE = Path(__file__).resolve().parent
SHOTS = 1 << 22
EPSILON = 0.2
SEED = 20213031
TIMES = (0, 0.5, 1, 2, 4, 8)


def real(x):
    return round(float(x), 9)


def shot(p, rng):
    p = real(p)
    assert 0 <= p <= 1
    return int(rng.binomial(SHOTS, p))


def generators():
    # Archive Q convention for fundamental stocks, vacant reference first.
    eye = np.eye(6, dtype=complex)
    vacuum, red, green, blue, upper, lower = eye
    updown = np.outer(upper, lower)
    weak = [
        (updown + updown.T) / 2,
        (updown - updown.T) / (2j),
        (np.outer(upper, upper) - np.outer(lower, lower)) / 2,
    ]
    hypercharge = np.diag([0, 1 / 3, 1 / 3, 1 / 3, -0.5, -0.5])
    colour = []
    for i, j in ((red, green), (red, blue), (green, blue)):
        ij = np.outer(i, j)
        colour.extend(((ij + ij.T) / 2, (ij - ij.T) / (2j)))
    colour.extend(
        (np.diag([0, 1, -1, 0, 0, 0]) / 2, np.diag([0, 1, 1, -2, 0, 0]) / np.sqrt(12))
    )
    return weak, hypercharge, colour


def preparations():
    empty, up, down = np.eye(6)[[0, 4, 5]]
    left, right = np.outer(up, empty), np.outer(empty, up)
    return {
        "native_weak_singlet": [
            (1, (np.outer(up, down) - np.outer(down, up)) / np.sqrt(2))
        ],
        "upper_upper_reference": [(1, np.outer(up, up))],
        "one_upper_balanced_plus": [(1, (left + right) / np.sqrt(2))],
        "one_upper_balanced_minus": [(1, (left - right) / np.sqrt(2))],
        "one_upper_quarter_phase": [(1, (left + 1j * right) / np.sqrt(2))],
        "one_upper_dephased": [(0.5, left), (0.5, right)],
    }


def odd_probability(arm, generator, x):
    pulse = expm(1j * x * generator)
    answer = 0.0
    for weight, pair in arm:
        turned = pulse @ pair
        answer += weight * np.linalg.norm((turned - turned.T) / 2) ** 2
    return answer


def curvature(arm, generator):
    answer = 0.0
    for weight, pair in arm:
        first = 1j * generator @ pair
        second = 1j * generator @ first
        odd = (pair - pair.T) / 2
        d_odd = (first - first.T) / 2
        dd_odd = (second - second.T) / 2
        answer += 2 * weight * (np.linalg.norm(d_odd) ** 2 + np.vdot(odd, dd_odd).real)
    return answer


def stiffness(rng):
    weak, hypercharge, colour = generators()
    records = []
    for ratio in (0.5, 1.0):
        basis = [*weak, ratio * hypercharge]
        for name, arm in preparations().items():
            hessian = np.diag([curvature(arm, pulse) for pulse in basis])
            for i in range(4):
                for j in range(i):
                    value = (
                        curvature(arm, basis[i] + basis[j])
                        - hessian[i, i]
                        - hessian[j, j]
                    ) / 2
                    hessian[i, j] = hessian[j, i] = value
            probes = {
                "T1": weak[0],
                "T2": weak[1],
                "T3": weak[2],
                "gprime_Y": basis[3],
                "Q": weak[2] + hypercharge,
                "neutral_orthogonal": (weak[2] - ratio * basis[3])
                / np.sqrt(1 + ratio**2),
            }
            probes.update({f"colour_{i + 1}": c for i, c in enumerate(colour)})
            views = {}
            for label, pulse in probes.items():
                ps = [odd_probability(arm, pulse, x) for x in (-EPSILON, 0, EPSILON)]
                views[label] = {
                    "curvature": real(curvature(arm, pulse)),
                    "p_minus_idle_plus": [real(p) for p in ps],
                    "odd_counts": [shot(p, rng) for p in ps],
                }
            if name == "one_upper_balanced_plus":
                assert np.allclose(
                    np.linalg.eigvalsh(hessian), [0, 1 / 8, 1 / 8, (1 + ratio**2) / 8]
                )
            if name == "upper_upper_reference":
                assert np.linalg.matrix_rank(hessian, tol=1e-12) == 2
            if name == "native_weak_singlet":
                assert np.allclose(hessian, np.diag([-0.5, -0.5, -0.5, 0]))
            assert all(abs(curvature(arm, c)) < 1e-12 for c in colour)
            records.append(
                {
                    "prepared_pair": name,
                    "supplied_gprime_over_g": ratio,
                    "hessian": hessian.round(9).tolist(),
                    "probes": views,
                }
            )
    return records


def chambers():
    archive = json.loads(tile_bytes())
    panels = {
        case["formation"]["partner_offset"]: case
        for case in archive["cases"]
        if case["board"] == "l202"
    }
    for label, fixture in fixtures():
        if label["board"] == "l13":
            modes = [fixture["partner_compact_mode"]]
        else:
            modes = panels[label["birth"]["partner_offset"]]["partner"]["modes"]
        for k, mode in enumerate(modes):
            yield label, fixture, k, np.array(mode)


def read_frequency(energies, coefficients, rng):
    # Reconstruct the line using only simulated detector counts and exposure settings.
    times = np.arange(256)
    amplitude = np.exp(-1j * np.outer(times, energies - 3)) @ coefficients
    x = np.array([shot((1 + z.real) / 2, rng) for z in amplitude])
    y = np.array([shot((1 + z.imag) / 2, rng) for z in amplitude])
    measured = (2 * x / SHOTS - 1) + 1j * (2 * y / SHOTS - 1)
    window = np.hanning(len(measured))
    centred = measured - np.average(measured, weights=window)
    transform_size = 16384
    spectrum = (
        np.fft.ifft(centred * window, n=transform_size) * transform_size / window.sum()
    )
    frequencies = 2 * np.pi * np.fft.fftfreq(transform_size)
    positive_bins = np.flatnonzero(frequencies > 0.05)
    peak = positive_bins[np.argmax(np.abs(spectrum[positive_bins]))]
    candidate = np.argmin(abs(frequencies - (np.sqrt(5) - 1) / 2))
    bin_phase = np.exp(1j * frequencies[candidate] * times)
    centred_weights = (
        window * (bin_phase - np.average(bin_phase, weights=window)) / window.sum()
    )
    simultaneous_noise = np.sqrt(
        4 * np.sum(abs(centred_weights) ** 2) * np.log(4 * 30 / 0.05) / SHOTS
    )
    return {
        "simultaneous_95_sampling_radius_for_30_fixed_bins": real(simultaneous_noise),
        "plus_counts_X": x.tolist(),
        "plus_counts_Y": y.tolist(),
        "amplitude_at_icosahedral_line": real(abs(spectrum[candidate])),
        "strongest_positive_from_counts": real(frequencies[peak]),
        "windowed_peak_amplitude": real(abs(spectrum[peak])),
    }


def spectroscopy(fixture, mode, radius, rng):
    adjacency = graph(fixture, radius)
    H, _ = exchange(adjacency, 1)
    energies, vectors = np.linalg.eigh(H.toarray())
    start = 12 * fixture["partner_index"]
    u = np.zeros(len(adjacency))
    u[start : start + 12] = mode
    assert np.allclose(H @ u, 3 * u) and np.isclose(u @ u, 1)
    edges = np.array(fixture["local_edges"])
    projections = np.zeros((len(u), len(edges)))
    for k, (a, b) in enumerate(edges):
        amplitude = (mode[a] - mode[b]) / 2
        projections[start + a, k] = amplitude
        projections[start + b, k] = -amplitude
    radial = projections.sum(axis=1)
    assert np.allclose(
        radial, 3 * u
    )  # uniform internal coupling only changes source phase
    mouths = fixture["cells"][fixture["partner_index"]]["mouths"]
    assert np.allclose(mode[mouths], 0)
    # A pi exchange pulse (a full SWAP) on individual links, in separate replicas.
    kicked = u[:, None] - 2 * projections
    weights = np.abs(vectors.T @ kicked) ** 2
    assert np.allclose(weights.sum(axis=0), 1)
    deltas, ids = np.unique(np.round(energies - 3, 8), return_inverse=True)
    lines = np.zeros((len(deltas), len(edges)))
    np.add.at(lines, ids, weights)
    distribution = lines.mean(axis=1)
    bands = {
        "below": real(distribution[deltas < 0].sum()),
        "elastic": real(distribution[deltas == 0].sum()),
        "above": real(distribution[deltas > 0].sum()),
    }
    positive = np.flatnonzero((deltas > 0) & (distribution > 1e-9))
    strongest = positive[np.argmax(distribution[positive])]
    index = int(np.argmax(np.linalg.norm(projections, axis=0)))
    times = []
    for t in TIMES:
        amplitude = np.exp(-1j * (energies - 3) * t) @ weights[:, index]
        probs = [(1 + amplitude.real) / 2, (1 + amplitude.imag) / 2]
        times.append(
            {
                "t": t,
                "return_XY": [real(amplitude.real), real(amplitude.imag)],
                "plus_counts_XY": [shot(p, rng) for p in probs],
            }
        )
    # A receiver on the other birth cell compares a local down label to the exposed arm.
    # Pulse its partner's pre-registered sensitive internal bond, before consulting the spectrum.
    receiver = fixture["source_gateway"]
    registered_link = {fixture["partner_gateway"], fixture["partner_internal_port"]}
    selected = next(i for i, edge in enumerate(edges) if set(edge) == registered_link)
    receiver_coeff = vectors[receiver] * (vectors.T @ kicked[:, selected])
    line_at = (5 + np.sqrt(5)) / 2
    receiver_residue = np.sum(
        receiver_coeff[np.isclose(energies, line_at, rtol=0, atol=1e-8)]
    )
    assert abs(u[receiver]) < 1e-12  # held compact arm is exactly dark at this receiver
    return {
        "radius_cells": radius,
        "ports": len(adjacency),
        "local_pulses": len(edges),
        "home_mouths": mouths,
        "uniform_internal_inelastic": 0,
        "any_gateway_inelastic": 0,
        "homogeneous_upper_inelastic": 0,
        "separate_link_pulses_mean_weight": bands,
        "strongest_positive_line": real(deltas[strongest]),
        "strongest_positive_absolute_weight": real(distribution[strongest]),
        "positive_lines_above_1e-9": len(positive),
        "measured_link": edges[index].tolist(),
        "Ramsey_return": times,
        "release_spectrum_from_XY": read_frequency(energies, weights.mean(axis=1), rng),
        "neighbour_detector": {
            "source_offset": fixture["cells"][0]["offset"],
            "source_mouth": receiver,
            "struck_partner_edge": edges[selected].tolist(),
            "held_response": 0,
            "signed_line_residue": real(receiver_residue),
            "release_spectrum_from_XY": read_frequency(energies, receiver_coeff, rng),
        },
        "lines": [[real(d), real(w)] for d, w in zip(deltas, distribution) if w > 1e-9],
    }


def colour_wave(fixture, rng):
    """Apply eight source turns from a uniform colour reference, then read the other mouth."""
    adjacency = graph(fixture, 3)
    h, _ = exchange(adjacency, 1)
    e, v = np.linalg.eigh(h.toarray())
    launch = 12 * fixture["partner_index"] + fixture["partner_gateway"]
    receiver = fixture["source_gateway"]
    assert receiver in adjacency[launch]
    transfer = np.sum(v[receiver] * v[launch] * np.exp(-1j * e))
    palette = np.eye(3, dtype=complex)
    probes = [a[1:4, 1:4] for a in generators()[2]]
    radii = np.array([max(abs(np.linalg.eigvalsh(a))) for a in probes])
    eps = 0.2
    curves = []
    stacked = []
    samples = []
    for chart, ref in zip(
        ("red", "green", "blue", "equal_coherent"),
        [*palette, palette.sum(axis=0) / np.sqrt(3)],
    ):
        base = np.outer(ref, ref.conj())
        jacobian = np.zeros((8, 8))
        all_counts = []
        central = np.zeros((8, 8))
        inferred = np.zeros((8, 8))
        for k, source in enumerate(probes):
            tangent = 1j * (source @ ref - np.vdot(ref, source @ ref) * ref)
            cross = np.outer(transfer * tangent, ref.conj())
            jacobian[:, k] = [
                np.trace(a @ (cross + cross.T.conj())).real for a in probes
            ]
            reads = []
            for sign in (-1, 1):
                trial = expm(1j * sign * eps * source) @ ref
                alpha = np.vdot(ref, trial)
                change = trial - alpha * ref
                local = alpha * ref + transfer * change
                density = (
                    np.outer(local, local.conj())
                    + (1 - abs(transfer) ** 2) * np.vdot(change, change).real * base
                )
                assert (
                    np.isclose(np.trace(density), 1)
                    and np.linalg.eigvalsh(density).min() > -1e-11
                )
                means = np.array([np.trace(a @ density).real for a in probes])
                counts = np.array(
                    [shot((1 + m / r) / 2, rng) for m, r in zip(means, radii)]
                )
                central[:, k] += sign * means / (2 * eps)
                inferred[:, k] += sign * radii * (2 * counts / SHOTS - 1) / (2 * eps)
                reads.append(counts.tolist())
            all_counts.append(reads)
        # Entrywise Hoeffding radius propagated through all 6 births, 4 charts, 64 pairs and 2 signs.
        settings = 6 * 4 * 8 * 8 * 2
        shot_bound = (
            8
            * (2 * radii.max() / eps)
            * np.sqrt(np.log(2 * settings / 0.05) / (2 * SHOTS))
        )
        total_bound = shot_bound + np.linalg.norm(central - jacobian, ord=2)
        singular = np.linalg.svd(inferred, compute_uv=False)
        assert np.linalg.matrix_rank(jacobian, tol=1e-9) == 4
        assert singular[3] > total_bound and singular[4] < total_bound
        stacked.append(jacobian)
        samples.append(inferred)
        curves.append(
            {
                "chart": chart,
                "one_port_exact_rank": 4,
                "signed_counts_by_source": all_counts,
                "measured_singular_values": [real(x) for x in singular],
                "simultaneous_95_operator_radius_including_drive_bias": real(
                    total_bound
                ),
            }
        )
    aggregate = np.vstack(stacked)
    assert np.linalg.matrix_rank(aggregate, tol=1e-9) == 8
    return {
        "radius": 3,
        "exchange_time": 1,
        "pulse_radians": eps,
        "prepared_background": "aligned colour fundamental",
        "launch_port": launch,
        "receiver_port": receiver,
        "transfer_amplitude": [real(transfer.real), real(transfer.imag)],
        "Q_per_port_including_hold": "1/3",
        "excess_Q_over_hold": 0,
        "prepared_chart_comparisons": curves,
        "stacked_exact_rank": 8,
        "stacked_measured_singular_values": [
            real(x) for x in np.linalg.svd(np.vstack(samples), compute_uv=False)
        ],
    }


def run():
    rng = np.random.default_rng(SEED)
    panels = []
    colour_rng = np.random.default_rng(SEED + 1)
    colour_reports = []
    for label, fixture, index, mode in chambers():
        if index == 0:
            colour_reports.append(
                {**label, "colour_turn_transfer": colour_wave(fixture, colour_rng)}
            )
        panels.append(
            {
                **label,
                "compact_basis_member": index,
                "scalar_comparisons": [
                    spectroscopy(fixture, mode, radius, rng) for radius in (1, 2, 3)
                ],
            }
        )
    return {
        "shot_seed": SEED,
        "colour_shot_seed": SEED + 1,
        "shots_per_setting": SHOTS,
        "pulse_radians_for_stiffness": EPSILON,
        "release_clock": "commissioned exchange exposure, unit spacing, 256 exposure settings and independent replicas for each quadrature",
        "weak_pair_comparisons": stiffness(rng),
        "compact_spectra": panels,
        "remote_colour_comparisons": colour_reports,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE / "electroweak-stiffness.json")
    args = parser.parse_args()
    args.out.write_text(json.dumps(run(), indent=2) + "\n")
