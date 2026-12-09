"""Test every allowed single-contact readout setting against the original stationary energy."""

import argparse
from pathlib import Path
from itertools import combinations
import json
from math import ceil, floor, log, pi, sqrt

import numpy as np
import sympy as sp

from . import calorimeter as meter


def moments(geometry, owners, edges, words, h, swaps):
    _, terms, _, _ = meter.matched_rim.release.chamber(edges)
    n = h.rows
    integer_h = 18 * h
    assert integer_h.charpoly().as_poly().sqf_part().degree() == n
    matrix = np.array(integer_h, dtype=int).astype(object)
    current = np.eye(n, dtype=int).astype(object)
    powers = [current]
    for _ in range(n):
        current = current @ matrix
        powers.append(current)
    diagonal = sp.Matrix([[p[i, i] for p in powers[:-1]] for i in range(n)])
    energy = sp.Matrix([[sum(p.diagonal()) / sp.Integer(18) for p in powers[1:]]])
    settings = [diagonal]
    for term, swap in zip(terms, swaps, strict=True):
        setting = diagonal.copy()
        for i in range(n):
            j = next(j for j in range(n) if swap[i, j])
            if j <= i:
                continue
            # Nonselective spectral read of the actual two-word contact.
            bias = term[i, i] - term[j, j]
            exchange = term[i, j]
            offdiag = sp.Matrix([[p[i, j] for p in powers[:-1]]])
            traceless = (
                bias
                * (
                    bias * (diagonal[i, :] - diagonal[j, :]) / 2
                    + 2 * exchange * offdiag
                )
                / (bias**2 + 4 * exchange**2)
            )
            average = (diagonal[i, :] + diagonal[j, :]) / 2
            setting[i, :] = average + traceless
            setting[j, :] = average - traceless
        settings.append(setting)
    marks = meter.flux_marks(geometry, owners, edges, words)
    maps = {
        mark: [meter.group_rows(marks[mark - 3])[1] * s for s in settings]
        for mark in (5, 6)
    }
    return maps, energy, powers, terms


def certify(settings, energy, mark):
    # The candidate covers below came from discovery numerical ranks. Exact
    # checks of the endpoints certify every subset, including all failed ones.
    winners = [(1, 3, 4)] if mark == 5 else [(1, i, j) for i in (2, 3) for j in (4, 5)]
    subsets = [s for n in range(1, 7) for s in combinations(range(6), n)]
    for ids in winners:
        a = sp.Matrix.vstack(*(settings[i] for i in ids))
        assert len(a.T.to_DM().rref_den(method="FF")[2]) == energy.cols
    failures = [s for s in subsets if not any(set(w) <= set(s) for w in winners)]
    maximal_failures = [
        s for s in failures if not any(set(s) < set(another) for another in failures)
    ]
    failure_dimensions = []
    for ids in maximal_failures:
        a = sp.Matrix.vstack(*(settings[i] for i in ids))
        invisible = a.to_DM().nullspace().to_Matrix().T
        assert a * invisible == sp.zeros(a.rows, invisible.cols)
        assert any(energy * invisible)
        failure_dimensions.append(invisible.cols)
    return winners, dict(
        minimal_settings=winners,
        maximal_failures=maximal_failures,
        invisible_dimensions=failure_dimensions,
        excluded_subsets=len(failures),
        successful_subsets=len(subsets) - len(failures),
    )


def arm_coefficients(powers, selectors, h, swaps):
    """Two accessible stationary sources known to tie the passive sharp instrument."""
    counter = json.loads((meter.HERE / "result.json").read_bytes())[
        "unrestricted_stationary_control"
    ]
    a, b = counter["even_and_odd_pair_word_indices"]
    assert swaps[0][a, b] == 1
    parity_weight = sp.Rational(counter["parity_probability_per_arm"])
    correction = sp.Matrix(
        list(map(sp.Rational, counter["signed_selector_correction"]))
    )
    n = h.rows
    start = []
    for sign in (1, -1):
        rho = sp.diag(*(selectors * correction.applyfunc(lambda x: max(-sign * x, 0))))
        rho[a, a] += parity_weight / 2
        rho[b, b] += parity_weight / 2
        rho[a, b] = rho[b, a] = sign * parity_weight / 2
        assert rho.trace() == 1
        start.append(rho)
    traces = [sum(p.diagonal()) for p in powers]
    power = powers[-1]
    for _ in range(n - 2):
        power = power @ (18 * np.array(h, dtype=object))
        traces.append(sum(power.diagonal()))
    gram = sp.Matrix(n, n, lambda i, j: traces[i + j]).to_DM()
    coefficients = []
    for rho in start:
        entries = rho.todok()
        rhs = sp.Matrix(
            [
                sum(value * p[j, i] for (i, j), value in entries.items())
                for p in powers[:-1]
            ]
        )
        numerator, denominator = gram.solve_den(rhs.to_DM())
        coefficients.append(numerator.to_Matrix() / denominator)
    return coefficients


def check_control(mark, ids, settings, energy, arms, swaps, terms):
    measurements = sp.Matrix.vstack(*(settings[i] for i in ids))
    dm = measurements.to_DM()
    sol, den = (dm.transpose() * dm).solve_den(energy.T.to_DM())
    scores = (dm * sol).to_Matrix() / den
    assert scores.T * measurements == energy
    score_array = np.array(scores, float).reshape(len(ids), -1)
    widths = np.ptp(score_array, axis=1)
    # Every unbooked edge can supply off-diagonal phase invisible to this
    # readout outside the stationary class. Find one unshared swap pair.
    outside = None
    for k in set(range(1, 6)) - set(ids):
        for i, j in combinations(range(terms[k - 1].rows), 2):
            if swaps[k - 1][i, j] and not any(swaps[s - 1][i, j] for s in ids):
                assert sum(term[i, j] for term in terms) == -sp.Rational(1, 2)
                outside = [i, j, k]
                break
        if outside:
            break
    assert outside
    exact = (energy * (arms[0] - arms[1]))[0]
    counts = []
    copies = 2**27
    rng = np.random.default_rng(260027 + mark)
    estimates = []
    for rho in arms:
        bank = []
        value = 0.0
        for s, score in zip(ids, score_array, strict=True):
            probs = settings[s] * rho
            assert min(probs) >= 0 and sum(probs) == 1
            observed = rng.multinomial(copies, [float(x) for x in probs])
            bank.append(observed.tolist())
            value += score @ observed / copies
        counts.append(bank)
        estimates.append(value)
    estimate = estimates[0] - estimates[1]
    # Simultaneous 99% on the two two-arm score differences; separately
    # allow rounded old preparation waits and rounded one-contact waits.
    error = sqrt(log(400) * sum(widths**2) / copies)
    error += 2 * sum(widths) * (sqrt(30) * 1e-8 + pi * 2**-40 / 2 + 16 / 2**32)
    lo = floor((estimate - error) * 10**6) / 10**6
    hi = ceil((estimate + error) * 10**6) / 10**6
    assert lo <= float(exact) <= hi < 0
    return dict(
        settings=ids,
        rounded_scores_12dp=np.round(score_array, 12).tolist(),
        score_ranges=widths.tolist(),
        copies_per_arm_per_setting=copies,
        bins=counts,
        exact_contrast=float(exact),
        estimated_contrast=float(estimate),
        simultaneous_99_interval=[lo, hi],
        outside_stationary_invisible_pair_and_contact=outside,
    )


def run(archive=None):
    geometry, owners, edges, words, h, swaps, selectors = meter.chamber(archive)
    maps, energy, powers, terms = moments(geometry, owners, edges, words, h, swaps)
    arms = arm_coefficients(powers, selectors, h, swaps)
    output = {}
    for mark, settings in maps.items():
        winners, report = certify(settings, energy, mark)
        report["parity_control"] = check_control(
            mark, winners[0], settings, energy, arms, swaps, terms
        )
        output[str(mark)] = report
    return dict(
        design_commit="e607047f6",
        release=geometry["release"],
        manifest_sha256=geometry["manifest_sha256"],
        original_contacts=[[owners[a], owners[b]] for a, b in edges],
        marks=output,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--verify", action="store_true")
    options = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Verification requires assertions.")
    result = run(options.archive)
    if options.verify:
        assert json.loads(json.dumps(result)) == json.loads(
            (meter.HERE / "active.json").read_bytes()
        )
        print("Verified 126 setting subsets and both stationary-energy controls.")
    else:
        print(json.dumps(result, indent=2))
