"""Read the tagged source using only local stock changes of a charged exchange clock."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from itertools import combinations
from math import ceil, floor, log, sqrt
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np
import sympy as sp

from .....electric import swap_term
from ....row_26.tagged_mass_response.remote_calorimeter import active_readout as active
from .. import material_hands as hands

HERE = Path(__file__).resolve().parent
IV = MPIntervalContext()
IV.dps = 45
N = 2**29
TAU = 60
SETTINGS = [1, 3, 4]


def interval(q):
    q = Q(q)
    return IV.mpf(q.numerator) / q.denominator


def certify_clock(bins, labels):
    gaps, exact_probs, probabilities, held, cosines = [], [], [], [], []
    for f in bins:
        a, b = labels
        term = swap_term(a, b, f)
        assert (term.left, term.right, term.flux, term.amplitude) == (b, a, f + 4, 1)
        bias = (term.flux**2 - f**2) / 18
        assert bias == (4 * f + 8) / 9
        g2 = 1 + bias**2
        omega = IV.sqrt(interval(g2))
        cosines.append(IV.cos(TAU * omega))
        # This propagation uses the actual two-word generator, apart from a scalar.
        h = np.array([[0, -0.5], [-0.5, float(bias)]])
        energies, rotation = np.linalg.eigh(h)
        times = [k * TAU for k in range(1, 15)] + [43]
        one = []
        for t in times:
            amplitude = (rotation @ (np.exp(-1j * energies * t) * rotation[0]))[1]
            one.append(abs(amplitude) ** 2)
        exact = [(1 - IV.cos(t * omega)) / (2 * interval(g2)) for t in times]
        assert (
            max(abs((float(x.a) + float(x.b)) / 2 - p) for x, p in zip(exact, one))
            < 2e-13
        )
        gaps.append(str(g2))
        probabilities.append(one[:-1])
        held.append(one[-1])
        exact_probs.append(exact[:-1])
    ordered = sorted(cosines, key=lambda x: float(x.a))
    separation = min(float((y - x).a) for x, y in zip(ordered, ordered[1:]))
    assert separation > 0.025 and max(float(x.b) for x in cosines) < 1
    return np.array(probabilities).T, exact_probs, np.array(held), gaps, separation


def readout_weights(p, exact_p, scores):
    # Probabilities of the fourteen outputs sum to one within each source setting.
    # The rationalized coefficients below furnish a verified score without an inverse error.
    scores = list(scores)
    offset = round(float(sum(scores) / len(scores)), 10)
    coefficients = np.round(np.linalg.solve(p.T, np.array(scores, float) - offset), 10)
    qcoef = [interval(str(x)) for x in coefficients]
    residuals = [
        abs(
            interval(str(offset))
            + sum(q * v for q, v in zip(qcoef, col))
            - interval(score)
        )
        for col, score in zip(exact_p, scores)
    ]
    assert max(float(x.b) for x in residuals) < 1e-8
    return coefficients, offset


def bank(p, exact_p, setting_scores, arms, rng, target, preparation_tv):
    decoders = [readout_weights(p, exact_p, score) for score in setting_scores]
    estimates, sample_counts = [], []
    for arm in arms:
        estimate = 0.0
        row = []
        for distribution, (coeffs, offset) in zip(arm, decoders, strict=True):
            assert min(distribution) >= 0 and sum(distribution) == 1
            probabilities = p @ np.asarray(distribution, float).ravel()
            samples = rng.binomial(N, probabilities)
            row.append(samples.tolist())
            estimate += offset + coeffs @ (samples / N)
        estimates.append(estimate)
        sample_counts.append(row)
    delta = estimates[0] - estimates[1]
    # Three two-arm contrasts. Independent binary banks at every dwell and setting.
    # The last term is conservative for a 1e-6 absolute contact-action error per dwell.
    norm = sum(c @ c for c, _ in decoders)
    total = sum(sum(abs(c)) for c, _ in decoders)
    error = sqrt(log(600) * norm / N) + 2e-8 * len(decoders) + total * 1e-6
    error += 2 * preparation_tv * sum(float(max(s) - min(s)) for s in setting_scores)
    ci = [floor((delta - error) * 1e7) / 1e7, ceil((delta + error) * 1e7) / 1e7]
    assert ci[0] <= float(target) <= ci[1] and ci[0] * ci[1] > 0, (ci, float(target))
    return dict(
        true_contact_units=round(float(target), 10),
        counts=sample_counts,
        clock_estimate=round(delta, 8),
        interval_99=ci,
    )


def matched_meter(exact_p, p, arms, targets, basis):
    """Certify identifiability on the two-dimensional matched-source subspace."""
    assert basis[0][0] == 0 != basis[1][0] and basis[1][12] == 0 != basis[0][12]
    distributions = [plus - minus for plus, minus in arms]
    entries = [
        [
            sum(interval(weight) * col[k] for weight, col in zip(d, exact_p))
            for d in distributions
        ]
        for k in range(14)
    ]
    energy = list(map(interval, targets))
    # Each individual tested dwell admits a source contrast with zero signal and nonzero energy.
    for x, y in entries:
        cross = x * energy[1] - y * energy[0]
        assert cross.a > 0 or cross.b < 0
    candidates = []
    for i, j in combinations(range(14), 2):
        (a, b), (c, d) = entries[i], entries[j]
        det = a * d - b * c
        if not (det.a > 0 or det.b < 0):
            continue
        weights = [
            (d * energy[0] - c * energy[1]) / det,
            (a * energy[1] - b * energy[0]) / det,
        ]
        high_norm = sum(float(abs(w).b) ** 2 for w in weights)
        candidates.append((high_norm, i, j, weights))
    _, i, j, weights = min(candidates, key=lambda c: c[0])
    w = np.array([round(float(v.a), 10) for v in weights])
    # Quantized coefficients, valid for any normalized selector contrast in the span.
    residuals = [
        abs(
            interval(str(w[0])) * entries[i][t]
            + interval(str(w[1])) * entries[j][t]
            - energy[t]
        )
        for t in (0, 1)
    ]
    uniform_bias = residuals[0] / abs(interval(basis[0][12])) + residuals[1] / abs(
        interval(basis[1][0])
    )
    assert uniform_bias.b < 1e-8
    # A fresh mixture, withheld from the clock acquisitions, with independent binary banks.
    high = (arms[0][0] + 2 * arms[1][0]) / 3
    low = (arms[0][1] + 2 * arms[1][1]) / 3
    total = 2**21
    rng = np.random.default_rng(20320061)
    banks = [
        rng.binomial(total, p[[i, j], :] @ np.asarray(v, float).ravel())
        for v in (high, low)
    ]
    estimate = w @ ((banks[0] - banks[1]) / total)
    expected = float((targets[0] + 2 * targets[1]) / 3)
    half = sqrt(log(200) * sum(w * w) / total) + 1e-8 + sum(abs(w)) * (1e-6 + 2e-7)
    ci = [floor((estimate - half) * 1e7) / 1e7, ceil((estimate + half) * 1e7) / 1e7]
    assert ci[0] <= expected <= ci[1] and ci[0] > 0
    return dict(
        dwell_actions=[TAU * (i + 1), TAU * (j + 1)],
        coefficients=w.tolist(),
        tested_single_dwells=14,
        two_arm_counts=[b.tolist() for b in banks],
        copies_per_binary_bank=total,
        expected=round(expected, 10),
        estimated=round(estimate, 10),
        interval_99=ci,
    )


def run(archive=None):
    if not __debug__:
        raise RuntimeError("Run the finite checks with assertions enabled.")
    meter = active.meter
    geometry, owners, edges, words, h, swaps, selectors = meter.chamber(archive)
    if archive is not None:
        raw = (
            archive
            / geometry["release"]
            / "observations"
            / geometry["run"]
            / "manifest.json"
        )
        assert sha256(raw.read_bytes()).hexdigest() == geometry["manifest_sha256"]
    labels = [geometry["stocks"][str(i)] for i in (203, 200)]
    neutral = json.loads((hands.HERE / "material-hands.json").read_bytes())["apparatus"]
    if archive is not None:
        assert hands.acquire_apparatus(archive, geometry) == neutral
    hands.check_clock_actions(neutral["mounts"])
    current = meter.flux_marks(geometry, owners, edges, words)[2]
    bins, gather = meter.group_rows(current)
    assert bins == [Q(i, 81) for i in range(-8, 6)] and labels == [5, 1]
    p, exact_p, held, gaps, sep = certify_clock(bins, labels)
    dephased, _, _ = meter.matched_rim.stationary_diagonals(h, selectors)
    rows = gather * dephased
    scores = (h.diagonal() * selectors) * rows.inv(method="DM")
    assert scores * rows == h.diagonal() * selectors
    variance = json.loads(
        (meter.HERE.parent / "released_source/central-variance.json").read_bytes()
    )
    counts, held_readings, early = {}, {}, {}
    variance_arms, targets, basis = [], [], []
    rng = np.random.default_rng(20320060)
    for k, record in [
        ("variance_one", variance),
        ("variance_two", variance["independent_comparison"]),
    ]:
        sign = sp.Matrix(
            [
                sp.Rational(record["selector_weights"].get(str(i), "0"))
                for i in range(selectors.cols)
            ]
        )
        arm = [rows * sign.applyfunc(lambda x: max(s * x, 0)) for s in (1, -1)]
        prob = [float(held @ np.asarray(x, float).ravel()) for x in arm]
        held_readings[k] = [round(x, 12) for x in prob]
        true = (scores * (arm[0] - arm[1]))[0]
        variance_arms.append(arm)
        targets.append(true)
        basis.append(sign)
        counts[k] = bank(
            p, exact_p, [list(scores)], [[x] for x in arm], rng, true, 1e-7
        )
        second = [sp.Rational(x) for x in gaps]
        # -P''''(0)/P''(0) is an independently expressible spectral second moment.
        moment = (sp.Matrix([second]) * (arm[0] - arm[1]))[0]
        assert moment == sp.Rational(112, 59049) * true and moment > 0
        early[k] = float(moment)
    minimal = matched_meter(exact_p, p, variance_arms, targets, basis)
    settings, energy, powers, _ = active.moments(
        geometry, owners, edges, words, h, swaps
    )
    maps = [settings[5][i] for i in SETTINGS]
    m = sp.Matrix.vstack(*maps).to_DM()
    proj, den = (m.transpose() * m).solve_den(energy.T.to_DM())
    score = (m * proj).to_Matrix() / den
    assert score.T * m.to_Matrix() == energy
    source = active.arm_coefficients(powers, selectors, h, swaps)
    parity = [[mat * x for mat in maps] for x in source]
    target = (energy * (source[0] - source[1]))[0]
    assert settings[5][0] * (source[0] - source[1]) == sp.zeros(len(bins), 1)
    counts["active_parity"] = bank(
        p,
        exact_p,
        [list(score[i * 14 : (i + 1) * 14]) for i in range(3)],
        parity,
        rng,
        target,
        1e-7,
    )
    return dict(
        release=geometry["release"],
        run=geometry["run"],
        manifest_sha256=geometry["manifest_sha256"],
        receiver=203,
        charged_partner=200,
        neutral_partner=202,
        stocks=labels,
        flux_bins=list(map(str, bins)),
        squared_frequencies=gaps,
        neutral_frequency="1",
        spacing=TAU,
        dwells=14,
        active_settings=SETTINGS,
        minimum_cosine_separation_lower=floor(sep * 1e8) / 1e8,
        experimental_matrix_condition=round(np.linalg.cond(p), 8),
        held_dwell_43=held_readings,
        second_moment_contrast=early,
        squared_frequency_moment_per_source_energy="112/59049",
        two_dwell_comparison=minimal,
        copies_per_binary_bank=N,
        maximum_dwell_error=1e-6,
        comparisons=counts,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--verify", action="store_true")
    opts = parser.parse_args()
    result = run(opts.archive)
    if opts.verify:
        if result != json.loads((HERE / "result.json").read_bytes()):
            raise ValueError("Clock receipt differs")
        print(
            "Verified the two local clocks, all fourteen bins and three source comparisons."
        )
    else:
        print(json.dumps(result, indent=2))
