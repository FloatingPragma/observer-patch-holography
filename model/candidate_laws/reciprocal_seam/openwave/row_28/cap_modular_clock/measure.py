"""Compare a two-face modular clock with two signals read on observer 0's electrical seam."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import acos, asin, cos, log, pi, sqrt
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.stats import chi2, norm

from ....clocks.audit import GAP, SWING, pulse_probabilities
from ...row_02.tagged_radar import measure as mount

HERE = Path(__file__).resolve().parent
COPIES = 2**19
TAIL = 0.01 / 200  # 28 seam means, 42 binary hand probabilities, two variance intervals
H = Fraction(1, 3)


def interval_variance(ss, dof):
    return [float(ss / chi2.ppf(1 - TAIL, dof)), float(ss / chi2.ppf(TAIL, dof))]


def cap_vacuum(vac, caps, faces, rng):
    local = vac.with_centring("potential")
    canonical = np.array([1.0, -1.0]) / sqrt(2)
    center = np.ones(2)
    x, p = local.Xq(faces), local.Pf(faces)
    vq = canonical @ x @ canonical
    vz = center @ p @ center
    vpz = canonical @ p @ center
    vp = canonical @ p @ canonical - vpz**2 / vz
    nu = sqrt(vq * vp)
    gap = log((nu + 0.5) / (nu - 0.5))
    red = caps.Reduction(local.A_rows(faces), local.B_rows(faces))
    assert red.resolved[0] and abs(gap - red.eps[0]) < 1e-10

    # Independent preparations for Q and the mutually commuting pair (P,Z).
    # Fit an intercept and slope in P versus the measured central flux Z.
    q = rng.normal(0, sqrt(vq), COPIES)
    ps = rng.multivariate_normal(np.zeros(2), p, COPIES, method="cholesky")
    rel, total = ps @ canonical, ps @ center
    rel -= rel.mean()
    total -= total.mean()
    slope = rel @ total / (total @ total)
    residual = rel - slope * total
    sum_q = float((q - q.mean()) @ (q - q.mean()))
    sum_p = float(residual @ residual)
    iq = interval_variance(sum_q, COPIES - 1)
    ip = interval_variance(sum_p, COPIES - 2)
    inu = [sqrt(i * j) for i, j in zip(iq, ip)]
    assert inu[0] > 0.5
    ieps = [log((n + 0.5) / (n - 0.5)) for n in reversed(inu)]
    return {
        "copies_each": COPIES,
        "Q_centered_sum_squares": sum_q,
        "P_conditioned_residual_sum_squares": sum_p,
        "P_regression_slope": float(slope),
        "nu_interval": inu,
        "modular_gap_interval": ieps,
        "exact_gap_check": gap,
    }


def hand(rng, duty):
    epochs = np.arange(7)
    counts = rng.binomial(COPIES, pulse_probabilities(duty * epochs, GAP))
    phase = np.unwrap(
        np.arctan2(counts[:, 1] / COPIES - 1 / 6, counts[:, 0] / COPIES - 1 / 6)
    )
    per_axis = sqrt(log(1 / TAIL) / (2 * COPIES))
    radius = asin(sqrt(2) * per_axis / SWING)
    assert min(np.diff(phase)) > 2 * radius and max(np.diff(phase)) + 2 * radius < pi
    increment = (phase[-1] - phase[0]) / 6
    return {
        "copies": COPIES,
        "duty": duty,
        "clicks": counts.tolist(),
        "hand_radians_per_record": [
            float(increment - 2 * radius / 6),
            float(increment + 2 * radius / 6),
        ],
    }


def waveform(chart, stepper, vac, seam, index, owner_sign, rng):
    c = chart.C.toarray()
    shape = vac.U[:, index] / vac.s
    gain = owner_sign * c[seam] @ shape
    assert abs(gain) > 0.01
    # Match both sources on the cap initial seam difference. Each starts at zero raw flux.
    q = shape * (3.0 / gain)
    electric = c @ q
    magnetic = np.zeros(chart.F)
    raw = []
    for _ in range(7):
        raw.append(float(owner_sign * electric[seam]))
        stepper.step(electric, magnetic)
    physical = [raw[0]] + [(old + new) / 2 for old, new in zip(raw, raw[1:])]
    omega = 2 * asin(sqrt(vac.w[index]) * float(H) / 2)
    np.testing.assert_allclose(physical, 3 * np.cos(omega * np.arange(7)), atol=4e-12)

    raw_cov = vac.raw_covariance()[: chart.F, : chart.F]
    variance = float(c[seam] @ raw_cov @ c[seam])
    # Each number is the mean of independently prepared, Gaussian seam reads.
    # Fresh cohorts for the two endpoints and each sample avoid a two-time sharp read.
    sigma = sqrt(variance / COPIES)
    error = norm.ppf(1 - TAIL) * sigma
    samples = raw + np.array(rng.normal(0, sigma, len(raw)))
    peer = -np.asarray(raw) + rng.normal(0, sigma, len(raw))
    assert np.all(abs(samples + peer) <= 2 * error)
    centered = np.r_[samples[0], (samples[:-1] + samples[1:]) / 2]
    rlo = (centered[1] - error) / (centered[0] + error)
    rhi = (centered[1] + error) / (centered[0] - error)
    angle = [acos(rhi), acos(rlo)]
    # Hold the fourth mean out of the two-point angle calibration. The cosine
    # bounds use the fitted interval's endpoints and any extrema inside it.
    lo, hi = 4 * angle[0], 4 * angle[1]
    extremal = [cos(lo), cos(hi)] + [
        (-1) ** j for j in range(1, 5) if lo <= pi * j <= hi
    ]
    predicted = [
        a * y for a in (centered[0] - error, centered[0] + error) for y in extremal
    ]
    i4 = [float(centered[4] - error), float(centered[4] + error)]
    assert min(predicted) <= i4[1] and max(predicted) >= i4[0]
    return {
        "mode_index": index,
        "copies_per_owner_and_cut": COPIES,
        "launch_seam_gain_before_scaling": float(gain),
        "owner_signed_raw_means": samples.tolist(),
        "peer_signed_raw_means": peer.tolist(),
        "raw_mean_radius": float(error),
        "field_radians_per_record": angle,
        "fourth_Qbar_forecast": [float(min(predicted)), float(max(predicted))],
        "fourth_Qbar_read": i4,
        "native_angle_check": omega,
    }


def acquire(ldc):
    folder = ldc / "science/sphere_light"
    sys.path[:0] = [str(folder), str(ldc / "science/sphere_vacuum")]
    import chart as charts
    import light
    import vacuum
    import caps

    wiring = charts.load_wiring(
        subprocess.check_output(["node", str(folder / "export_wiring.mjs"), "1"])
    )
    for k, arr in zip(
        ("peers", "back", "enrolled"), mount.archives.archive(1), strict=True
    ):
        np.testing.assert_array_equal(wiring[k], arr)
    chart = charts.build(wiring)
    c = chart.C.toarray()
    slot, seam, orientation = next(
        (int(s), int(e), int(o))
        for s, e, o in zip(*chart.outward(0), strict=True)
        if np.count_nonzero(c[e]) == 2
    )
    peer = int(chart.peers[0, slot])
    faces = np.flatnonzero(c[seam])
    vac = vacuum.Vacuum(chart.C.T @ chart.C, chart.area())
    step = light.Stepper(chart)
    rng = np.random.default_rng(7832801)
    thermal = cap_vacuum(vac, caps, faces, rng)
    hands = {
        name: hand(rng, duty)
        for name, duty in [("observer_0", 1), ("peer", 1), ("double_duty", 2)]
    }
    tones = [
        waveform(chart, step, vac, seam, m, orientation, rng)
        for m in (0, len(vac.w) - 1)
    ]
    for row in tones:
        omin, omax = row["field_radians_per_record"]
        elo, ehi = thermal["modular_gap_interval"]
        hlo, hhi = hands["observer_0"]["hand_radians_per_record"]
        row["modular_parameter_per_hand_radian"] = [
            omin / (ehi * hhi),
            omax / (elo * hlo),
        ]
    assert tones[0]["fourth_Qbar_forecast"][0] > tones[1]["fourth_Qbar_read"][1]
    assert (
        tones[0]["modular_parameter_per_hand_radian"][1]
        < tones[1]["modular_parameter_per_hand_radian"][0]
    )

    # Choose the first exterior face sharing a seam with exactly one cap face.
    K = (c.T @ c).astype(int)
    j = next(
        i
        for i in range(chart.F)
        if i not in faces and np.count_nonzero(K[faces, i]) == 1
    )
    e = chart.C[:, j].toarray().ravel()
    b = np.zeros(chart.F)
    before = float(orientation * e[seam])
    assert before == 0
    step.step(e, b)
    mid = float((before + orientation * e[seam]) / 2)
    exact = (
        -(H**2)
        / 2
        * sum(
            Fraction(
                orientation * int(c[seam, f]) * int(K[f, j]) * 6, int(chart.area6[f])
            )
            for f in faces
        )
    )
    assert exact and abs(float(exact) - mid) < 1e-13
    reverse_e = -chart.C[:, j].toarray().ravel()
    parked_e = np.zeros(chart.S)
    for trial_e, value in [(reverse_e, -exact), (parked_e, Fraction())]:
        prior = trial_e[seam]
        trial_b = np.zeros(chart.F)
        step.step(trial_e, trial_b)
        assert abs(float(value) - orientation * (prior + trial_e[seam]) / 2) < 1e-13
    control = {
        "emitter_face": j,
        "cap_initial_seam_difference": before,
        "both_initial_face_fluxes": [0, 0],
        "parked_at_first_read": 0,
        "active_first_midpoint": str(exact),
        "reverse_first_midpoint": str(-exact),
    }
    archive = mount.RER / mount.archives.RUNS / f"level1-seed{mount.SEED}.npz"
    return {
        "release": "20261203-electric-seams-v1",
        "level": 1,
        "seed": mount.SEED,
        "archive_sha256": sha256(archive.read_bytes()).hexdigest(),
        "manifest_sha256": sha256(
            (archive.parent / "manifest.json").read_bytes()
        ).hexdigest(),
        "cap_faces": faces.tolist(),
        "areas_sixths": chart.area6[faces].tolist(),
        "owners": [0, peer],
        "slot_at_zero": slot,
        "seam": seam,
        "vacuum_bank": thermal,
        "hands": hands,
        "tones": tones,
        "exterior_control": control,
    }


def verify(actual, saved):
    if isinstance(actual, dict):
        assert actual.keys() == saved.keys()
        for k in actual:
            verify(actual[k], saved[k])
    elif isinstance(actual, (tuple, list)):
        assert len(actual) == len(saved)
        for a, b in zip(actual, saved):
            verify(a, b)
    elif isinstance(actual, float):
        assert abs(actual - saved) < 1e-8 * max(1, abs(actual))
    else:
        assert actual == saved


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--ldc", type=Path, default=mount.RER.parent / "large-defect-collider"
    )
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    out = acquire(args.ldc.resolve())
    dst = HERE / "readings.json"
    if args.write:
        dst.write_text(json.dumps(out, indent=2) + "\n")
    else:
        verify(out, json.loads(dst.read_text()))
    print(
        "Owners",
        out["owners"],
        "modular gap",
        out["vacuum_bank"]["modular_gap_interval"],
    )
    for row in out["tones"]:
        print(
            row["field_radians_per_record"],
            row["modular_parameter_per_hand_radian"],
            row["fourth_Qbar_read"],
        )
    print(out["exterior_control"])
