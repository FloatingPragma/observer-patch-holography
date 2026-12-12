"""Reconstruct the radiative part of a 10 to 13 exchange from delayed returns."""

import argparse
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy.stats import beta, chi2

from ....electric import swap_term
from ...row_31.loop_phase import loop_phase

HERE = Path(__file__).resolve().parent
READINGS = HERE.parent / "closed_field_work" / "readings.json"
RECEIPT = HERE / "echo.json"
MODES = 26
H = 1 / 3
KAPPA = 18
TAIL = 1e-5
DELAYS = (4, 7)


def source_law(h=H):
    """Audit by the c2 chart. Return the c4 turn per record and single-kick means."""
    chart = loop_phase.level1_chart()
    seam = chart.seams.index((10, 13))
    d = swap_term(5, 0, 0).flux
    boundary, _, area = chart.matrices()
    m = boundary / np.sqrt(area)
    values, modes = np.linalg.eigh(m.T @ m)
    if not (abs(values[0]) < 1e-12 and values[1] > 0 and values[-1] <= 9 + 1e-12):
        raise ValueError("unexpected constant mode or c2 stiffness")
    lam = values[1:]
    response = m[seam] @ modes[:, 1:]
    theta = 2 * np.arcsin(h * np.sqrt(lam) / 2)
    omega = np.sin(theta) / h
    q = (d**2 / KAPPA) * response**2 / (2 * lam * omega)
    return theta, q


def _counts(values, size):
    k = np.asarray(values)
    if k.shape != (size,) or k.dtype.kind not in "iu" or np.any(k < 0):
        raise ValueError("incomplete or invalid counts")
    return k


def _poisson(counts, n):
    k = _counts(counts, MODES)
    low = np.zeros(MODES)
    low[k > 0] = chi2.ppf(TAIL, 2 * k[k > 0])
    return np.array([low, chi2.isf(TAIL, 2 * (k + 1))]) / (2 * n)


def _infer(data, *, gap_as_turn=False):
    if data["training_delay"] != 2 or data["shots_each_bank"] <= 0:
        raise ValueError("requires a two-record calibration bank")
    cal = data["mode_calibration"]
    n = cal["shots_each"]
    k = _counts(cal["quadrature_counts"], MODES)
    if n <= 0 or np.any(k > n):
        raise ValueError("invalid phase hand")
    e = sqrt(2 * log(2 / TAIL) / n)
    sine = 2 * k / n - 1 + np.array([[-e], [e]])
    # c2 implies 0 < theta <= pi/3, hence arcsin is single valued here.
    sine[1] = np.minimum(sine[1], np.sin(np.pi / 3))
    if np.any(sine[0] <= 0) or np.any(sine[0] > sine[1]):
        raise ValueError("unresolved or incompatible phase hand")
    angles = sine if gap_as_turn else np.arcsin(sine)
    bank = data["training"]["field_calorimeter"]
    mu = _poisson(bank["quanta_per_mode"], data["shots_each_bank"])
    return angles, mu / (4 * np.sin(angles[::-1]) ** 2)


def invert(data=None):
    """Count-only (lower, upper) arrays for the mode turns and single-kick means."""
    return _infer(json.loads(READINGS.read_bytes()) if data is None else data)


def returns(delay, angles, q):
    """Bound each returned occupation, including interior extrema of the cosine."""
    a, b = delay * angles
    ends = 4 * np.sin(delay * angles / 2) ** 2
    low, high = ends.min(axis=0), ends.max(axis=0)
    low[np.ceil(a / (2 * np.pi)) <= np.floor(b / (2 * np.pi))] = 0
    high[np.ceil((a - np.pi) / (2 * np.pi)) <= np.floor((b - np.pi) / (2 * np.pi))] = 4
    return q * np.array([low, high])


def phase_difference(data, angles):
    """Bounds for arg(C_4 conj(C_2)^2) from the two-record panel alone."""
    counts = data["training"]["field_calorimeter"]["quanta_per_mode"]
    mu = _poisson(counts, data["shots_each_bank"])
    sine = np.sin(2 * angles)
    low, high = sine.min(axis=0), sine.max(axis=0)
    high[(angles[0] <= np.pi / 4) & (np.pi / 4 <= angles[1])] = 1
    total = np.array([mu[0] @ low, mu[1] @ high])
    if total[1] >= np.pi:
        raise ValueError("unresolved phase wrap")
    return total


def _raw_phase_difference():
    """Exact c4 kick word. The static background drops out of this difference."""
    chart = loop_phase.level1_chart()
    seam = chart.seams.index((10, 13))
    d = chart.kick(seam, 10, swap_term(5, 0, 0).flux)

    def phase(n):
        return loop_phase.phase_kappa(chart, chart.zero(), [(d, n)], [(d, 0)]) / KAPPA

    return phase(4) - 2 * phase(2)


def _number_law(total):
    """Vacuum, one, and two or more quanta for a low-occupation displaced vacuum."""
    lo, hi = total
    if not (0 <= lo <= hi < 1):
        raise ValueError("outside the monotone one-quantum range")
    zero = np.exp(-total)
    return np.array([zero[::-1], total * zero, 1 - (1 + total) * zero])


def _observed(bank, n):
    k = _counts(bank["counts"], 3)
    if k.sum() != n:
        raise ValueError("missing terminal trials")
    # Marginal Clopper-Pearson limits for every bin, including empty bins.
    limits = np.zeros((3, 2))
    limits[:, 1] = 1
    x = k[k > 0]
    limits[k > 0, 0] = beta.ppf(TAIL, x, n + 1 - x)
    x = k[k < n]
    limits[k < n, 1] = beta.isf(TAIL, x + 1, n - x)
    return limits


def _disjoint(a, b):
    return (a[1] < b[0]) | (b[1] < a[0])


def _check(condition, detail):
    if not np.all(condition):
        raise ValueError(detail)


def compare_bank(delay, bank, n, bounds, gap_bounds):
    observed = _poisson(bank["quanta_per_mode"], n)
    terminal = _observed(bank, n)
    angles, q = bounds
    compared = {}
    for name, pair in (
        ("c4", bounds),
        ("reflected_turn", (np.pi - angles[::-1], q)),
        ("gap_as_turn_refitted", gap_bounds),
    ):
        mu = returns(delay, *pair)
        p = _number_law(mu.sum(axis=1))
        compared[name] = dict(
            disjoint_modes=np.flatnonzero(_disjoint(mu, observed)).tolist(),
            disjoint_bins=np.flatnonzero(_disjoint(p.T, terminal.T)).tolist(),
            predicted_number_bins=p.tolist(),
            predicted_visibility=np.sqrt(p[0]).tolist(),
        )
    match = compared["c4"]
    _check(not match["disjoint_modes"], "incompatible held mode counts")
    _check(not match["disjoint_bins"], "incompatible held number counts")
    return dict(observed_number_bins=terminal.tolist(), **compared)


def run():
    raw = READINGS.read_bytes()
    data = json.loads(raw)
    source = data["release_and_charge"]
    journal = HERE.parents[2] / "runs" / "level1-seed2026120113.npz"
    _check(
        source["release"] == "20261203-electric-seams-v1"
        and source["manifest_sha256"] == "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
        and source["archive_sha256"] == loop_phase.ARCHIVE_SHA256
        and source["archive_sha256"] == sha256(journal.read_bytes()).hexdigest()
        and source["birth"]["owners"] == [10, 11]
        and source["birth"]["charged_receiver"] == 10
        and source["receiver"] == 13
        and source["measured_shifts_in_thirds"] == [3, 0]
        and data["reference_colour_owners"] == [75, 76, 77]
        and data["operating_h"] == H
        and data["action_unit_in_thirds_squared"] == KAPPA,
        "different preparation, step or action",
    )
    angles, q = bounds = invert(data)
    phase = phase_difference(data, angles)
    gap_bounds = _infer(data, gap_as_turn=True)
    held = {
        str(n): compare_bank(
            n,
            data["held"][str(n)]["measurement"]["field_calorimeter"],
            data["shots_each_bank"],
            bounds,
            gap_bounds,
        )
        for n in DELAYS
    }

    # Source audit, outside the count-only decoder and the held comparisons.
    theta, law_q = source_law()
    for interval, exact in ((angles, theta), (q, law_q)):
        _check((interval[0] <= exact) & (exact <= interval[1]), "source outside inversion")
    raw_phase = _raw_phase_difference()
    np.testing.assert_allclose(
        law_q @ (2 * np.sin(2 * theta) - np.sin(4 * theta)), float(raw_phase),
        rtol=0, atol=1e-13,
    )
    _check(phase[0] <= float(raw_phase) <= phase[1], "phase difference mismatch")
    half_theta, half_q = source_law(H / 2)
    for delay in DELAYS:
        panel = held[str(delay)]
        for key, turns, means in (
            ("source_bins", theta, law_q),
            ("half_step_bins", half_theta, half_q),
        ):
            total = means @ (4 * np.sin(delay * turns / 2) ** 2)
            panel[key] = _number_law(np.array([total, total]))[:, 0].tolist()
        panel["source_visibility"] = sqrt(panel["source_bins"][0])
        vacuum = panel["observed_number_bins"][0]
        for p, (lo, hi) in zip(panel["source_bins"], panel["observed_number_bins"], strict=True):
            _check(lo <= p <= hi, "source number mismatch")
        _check(not vacuum[0] <= panel["half_step_bins"][0] <= vacuum[1], "step control tied")
    family = MODES + 2 * (MODES * (1 + len(DELAYS)) + 3 * len(DELAYS))
    return dict(
        source=source,
        readings_sha256=sha256(raw).hexdigest(),
        sampler_seeds=dict(calorimeters=220261210, sine_hands=220261211),
        tail=TAIL,
        joint_coverage_at_least=1 - TAIL * family,
        counts_only=dict(
            occupation=q.sum(axis=1).tolist(),
            vacuum_amplitude=np.exp(-q[::-1].sum(axis=1) / 2).tolist(),
            phase_difference_rad=phase.tolist(),
        ),
        source_law=dict(
            occupation=float(law_q.sum()),
            vacuum_amplitude=float(np.exp(-law_q.sum() / 2)),
            conserved_energy=float(law_q @ np.sin(theta) / H),
            mean_turn_generator_per_record=float(law_q @ theta),
            phase_difference_rad=str(raw_phase),
        ),
        held=held,
    )


def verify(actual, saved):
    if isinstance(actual, dict):
        _check(actual.keys() == saved.keys(), "different receipt keys")
        for key, item in actual.items():
            verify(item, saved[key])
    elif isinstance(actual, list):
        for item, expected in zip(actual, saved, strict=True):
            verify(item, expected)
    elif isinstance(actual, float):
        np.testing.assert_allclose(actual, saved, rtol=2e-10, atol=2e-12)
    else:
        _check(actual == saved, "different source or outcome")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.verify:
        verify(result, json.loads(RECEIPT.read_bytes()))
        print("Verified the count inversion and the four- and seven-record echoes.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
