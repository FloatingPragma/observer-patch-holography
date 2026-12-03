"""Fit a W scale, test the held-out neutral direction, and separate three source pulses."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.stats import beta

from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from ...observer_tests.scalar.electroweak_stiffness import chambers, graph, exchange

HERE = Path(__file__).resolve().parent
SHOTS = 1 << 25
SEED = 391307
W_GEV, W_ERR, Z_GEV = 80.3625, 0.0077, 91.1879
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
EY = np.eye(2)
ANGLE = 0.35


def click(p, rng):
    return int(rng.binomial(SHOTS, np.clip(p, 0, 1)))


def cp(n, total, alpha=0.0005):
    return (
        beta.ppf(alpha / 2, n, total - n + 1) if n else 0.0,
        beta.isf(alpha / 2, n + 1, total - n) if n < total else 1.0,
    )


def word(weights, axes, angle, steps):
    # Use only native H_p=-Q_p on the weak block, with vacant arm idle.
    single = [expm(-1j * angle * w * q / (2 * steps)) for w, q in zip(weights, axes)]
    cycle = EY.astype(complex)
    for u in [*single, *reversed(single)]:
        cycle = u @ cycle
    return np.linalg.matrix_power(cycle, steps)


def rotation_scale(odd_fraction):
    # Odd outcome on an equal two-path upper stock is [1-Re <up|U|up>]/2.
    return 2 * np.arccos(1 - 2 * odd_fraction) / ANGLE


def electroweak(rng):
    _, weak = oriented_cell_frames()
    axes = np.asarray(weak.evalf(), float).T
    axes /= np.linalg.norm(axes, axis=1)[:, None]
    assert np.allclose(axes.T @ axes, np.eye(3) * 4) and np.allclose(
        axes.sum(axis=0), 0
    )
    projectors = (EY + np.einsum("pi,ijk->pjk", axes, PAULI)) / 2
    # Protocol fixed before sampling: central coordinate and three equal-length port envelopes.
    central = np.ones(12) / 12
    envelopes = -np.sqrt(3) * axes.T / 12
    assert np.allclose(np.linalg.norm(envelopes, axis=1), np.linalg.norm(central))
    blanks, weak_samples, singlet_samples = [], [], []
    calibration_angle = 0.7
    for p, q in enumerate(projectors):
        counts = []
        components = []
        means = []
        for a in (0, 1):  # Z axis withheld from gain estimation
            vals = []
            for sign in (1, -1):
                prepared = (EY + sign * PAULI[a]) / 2
                contrast = float(np.trace(prepared @ q).real)
                bright = click((1 - np.sin(calibration_angle) * contrast) / 2, rng)
                vals.append((1 - 2 * bright / SHOTS) / np.sin(calibration_angle))
                counts.append(bright)
            components.append(vals[0] - vals[1])
            means.append(sum(vals))
        weak_samples.extend(components)
        singlet_samples.extend(means)
        blanks.append({"port": p, "calibration_counts_Xup_Xdown_Yup_Ydown": counts})
    g = float(np.sqrt(np.mean(np.square(weak_samples))))
    gp = float(np.mean(singlet_samples))
    predicted = W_GEV * np.hypot(g, gp) / g
    patterns = {}
    controls = {}
    fitted_gain = (g / gp) * np.sqrt((Z_GEV / W_GEV) ** 2 - 1)
    for settings, gain in (
        ("half_centre", 0.5),
        ("equal_word_norm", 1.0),
        ("pole_ratio_positive_control", fitted_gain),
    ):
        # Only the third arm has access to the external Z pole.
        gp_bound = gain * gp
        r = np.hypot(g, gp_bound)
        z_word = (g * envelopes[2] - gp_bound * gain * central) / r
        q_word = (gp_bound * envelopes[2] + g * gain * central) / r
        channels = {
            "W_x": envelopes[0],
            "W_y": envelopes[1],
            "Z": z_word,
            "photon_axis": q_word,
        }
        counts = {}
        for tag, weights in channels.items():
            records = []
            for sign in (-1, 1):
                u = word(weights, projectors, sign * ANGLE, 8)
                convergence = word(weights, projectors, sign * ANGLE, 16)
                assert np.max(abs(u - convergence)) < 1e-6
                records.append(click((1 - u[0, 0].real) / 2, rng))
            counts[tag] = {
                "odd_counts": records,
                "fitted_scale": float(rotation_scale(sum(records) / (2 * SHOTS))),
                "scale_interval": [
                    float(rotation_scale(v)) for v in cp(sum(records), 2 * SHOTS)
                ],
            }
        w_total = sum(sum(counts[k]["odd_counts"]) for k in ["W_x", "W_y"])
        measured_g = float(rotation_scale(w_total / (4 * SHOTS)))
        gl, gu = [rotation_scale(v) for v in cp(w_total, 4 * SHOTS)]
        zl, zu = counts["Z"]["scale_interval"]
        mass_interval = [(W_GEV - W_ERR) * zl / gu, (W_GEV + W_ERR) * zu / gl]
        fitted = W_GEV * counts["Z"]["fitted_scale"] / measured_g
        controls[settings] = {
            "port_gain_factor_on_centre": gain,
            "forward_Z_GeV_using_xy_calibration": W_GEV * r / g,
            "neutral_scale_from_held_out_counts_in_W_units": fitted / W_GEV,
            "held_out_Z_GeV_if_tree_stiffness_is_mass": fitted,
            "measurement_interval_GeV_with_one_sigma_W_anchor": mass_interval,
            "counts": counts,
        }
        if gain == 1:
            patterns = channels
    assert (
        controls["pole_ratio_positive_control"][
            "measurement_interval_GeV_with_one_sigma_W_anchor"
        ][0]
        < Z_GEV
        < controls["pole_ratio_positive_control"][
            "measurement_interval_GeV_with_one_sigma_W_anchor"
        ][1]
    )
    return (
        {
            "gauge_paper_benchmarks": {
                k: {
                    "supplied_sin2_theta": s,
                    "tree_Z_from_W_GeV": W_GEV / np.sqrt(1 - s),
                }
                for k, s in (
                    ("bare_plaquette", 3 / 8),
                    ("declared_running_at_mZ", 0.23074),
                    ("three_16_plus_16bar_at_mZ", 0.2056),
                )
            },
            "positive_control_fitted_central_word_gain": fitted_gain,
            "native_port_gain_meter": blanks,
            "source_shots_per_setting": SHOTS,
            "W_anchor_GeV": W_GEV,
            "held_out_Z_reference_GeV": Z_GEV,
            "fitted_g_from_native_XY": g,
            "fitted_gprime_from_native_XY": gp,
            "forward_Z_GeV_equal_word_norm": predicted,
            "unit_comparisons": controls,
        },
        word(patterns["W_x"], projectors, ANGLE, 8),
    )


def release(label, fixture, mode_index, mode, Wpulse, rng):
    h, _ = exchange(graph(fixture, 3), 1)
    energies, vectors = np.linalg.eigh(h.toarray())
    start = 12 * fixture["partner_index"]
    gateway = start + fixture["partner_gateway"]
    inside = start + fixture["partner_internal_port"]
    receiver = fixture["source_gateway"]
    u = np.zeros(len(h.toarray()))
    u[start : start + 12] = mode
    assert np.allclose(h @ u, 3 * u)
    wu = u.copy()
    wu[inside], wu[gateway] = u[gateway], u[inside]
    em = np.zeros_like(u, dtype=complex)
    em[inside] = -2j * u[inside]  # psi_plus minus psi_minus, electric angle pi/2
    f = vectors[receiver]
    times = np.arange(256)
    kernel = np.exp(-1j * np.outer(times, energies - 3)) * (f[None, :])
    angular_frequency = (np.sqrt(5) - 1) / 2
    envelope = np.hanning(len(times))
    envelope /= envelope.sum()
    coeff = envelope * np.exp(1j * times * angular_frequency)
    coeff -= envelope * np.sum(coeff)
    # A receiving calibration can be dark solely because the marked source port is a node.
    # Pick an alternate *from local source amplitudes only*, among bonds incident on the same mouth.
    neighbours = sorted(
        {b for a, b in fixture["local_edges"] if a == fixture["partner_gateway"]}
        | {a for a, b in fixture["local_edges"] if b == fixture["partner_gateway"]}
    )
    alternate = start + max(neighbours, key=lambda b: abs(mode[b]))
    alternate_em = np.zeros_like(u, dtype=complex)
    alternate_em[alternate] = -1j * u[alternate]
    alternate_marked = u.copy()
    alternate_marked[alternate], alternate_marked[gateway] = u[gateway], u[alternate]
    signals = {}
    for name, pulse in (
        ("odd_under_electric_reversal", em / 2),
        ("marked_scalar_exchange", wu),
        ("uniform_radial_release", u),
        ("alternate_odd_electric", alternate_em),
        ("alternate_marked_exchange", alternate_marked),
    ):
        tones = kernel @ (vectors.T @ pulse)
        counts_x = [click((1 + t.real) / 2, rng) for t in tones]
        counts_y = [click((1 + t.imag) / 2, rng) for t in tones]
        # EM detector is the phase-cycled amplitude difference divided by two. A coherent
        # source selector compares the two phase arms; held and marked arms use the same receiver.
        decoded = (2 * np.array(counts_x) / SHOTS - 1) + 1j * (
            2 * np.array(counts_y) / SHOTS - 1
        )
        measured = coeff @ decoded
        signals[name] = {
            "line_amplitude_from_counts": float(abs(measured)),
            "counts_x": counts_x,
            "counts_y": counts_y,
        }
    controls = {}
    transfer = (vectors[receiver] * vectors[gateway]) @ np.exp(-1j * energies)
    for label_, i, j, delta in (("W_minus_like", 0, 1, -1), ("W_plus_like", 1, 0, 1)):
        val = abs(transfer) ** 2 * abs(Wpulse[j, i]) ** 2
        flipped = click(val, rng)
        controls[label_] = {
            "background": "upper" if i == 0 else "lower",
            "single_tag_delta_Q": delta,
            "local_receiver_opposite_label_clicks": flipped,
            "idle_clicks": 0,
            "receipt_fraction": flipped / SHOTS,
        }
    return {
        **label,
        "compact_basis_member": mode_index,
        "receiver_offset": fixture["cells"][0]["offset"],
        "alternate_adjacent_port": alternate - start,
        "struck_partner_internal_port": fixture["partner_internal_port"],
        "line": angular_frequency,
        "phase_or_link_or_uniform": signals,
        "charged_flip_at_exposure_one": controls,
    }


def run():
    rng = np.random.default_rng(SEED)
    ew, w = electroweak(rng)
    series = [release(label, f, k, u, w, rng) for label, f, k, u in chambers()]
    # Threshold fixed from the training birth only. Report every remaining tag, including dark ports.
    training = series[0]["phase_or_link_or_uniform"]
    assert series[0]["board"] == "l13" and series[0]["birth"]["formation_rank"] == 8
    threshold = training["marked_scalar_exchange"]["line_amplitude_from_counts"] / 2
    for item in series:
        item["above_training_threshold"] = {
            k: v["line_amplitude_from_counts"] > threshold
            for k, v in item["phase_or_link_or_uniform"].items()
        }
    return {
        "seed": SEED,
        "shots_per_setting": SHOTS,
        "training_sensitive_half_amplitude": threshold,
        "ranked_candidates": [
            {
                "symbol": "photon",
                "lead": "native Q-sensitive booked port pulse",
                "mobile_comparison": "signed electric pulse on mobile weak stock",
                "mass": None,
                "physical_spin": None,
                "missing": "vacuum-supported transverse propagation",
            },
            {
                "symbol": "g",
                "lead": "charge-neutral colour rotation received across original birth seam",
                "tested_rank_one_aligned_reference": 4,
                "tested_rank_four_references": 8,
                "mass": None,
                "physical_spin": None,
                "missing": "same-reference adjoint dynamics and transverse readout",
            },
            {
                "symbol": "W-",
                "lead": "upper to lower weak flip on the aligned upper collar",
                "excess_Q": -1,
                "complement": "positive-phase single upper shared with vacancy, transverse stiffness",
                "mass": None,
                "physical_spin": None,
                "missing": "charged vector pole or channel-calibrated decay",
            },
            {
                "symbol": "W+",
                "lead": "lower to upper weak flip on the aligned lower collar",
                "excess_Q": 1,
                "complement": "positive-phase single upper shared with vacancy, transverse stiffness",
                "mass": None,
                "physical_spin": None,
                "missing": "charged vector pole or channel-calibrated decay",
            },
            {
                "symbol": "Z",
                "lead": "neutral broken generator on positive-phase vacancy/upper pair",
                "mass": None,
                "physical_spin": None,
                "missing": "independent physical coupling and neutral resonance",
            },
            {
                "symbol": "H",
                "lead": "native formed weak-singlet comparison and endpoint-symmetric source score",
                "alternative": "0.618 marked-link exchange transition",
                "mass": None,
                "physical_spin": None,
                "missing": "neutral spatial scalar resonance excited by radial drive",
            },
        ],
        "relative_drive_audit": ew,
        "mobile_source_receivers": series,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE / "boson_candidates.json")
    args = parser.parse_args()
    args.out.write_text(json.dumps(run(), indent=2) + "\n")
