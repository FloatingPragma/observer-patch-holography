"""Cross-check via the archived incidence matrix, direct diagonalization and receiver effects."""

from fractions import Fraction
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from ...row_26.tagged_mass_response.remote_calorimeter.reviewer import ingredients

HERE = Path(__file__).resolve().parent


def check():
    if not __debug__:
        raise RuntimeError("The independent input checks require assertions.")
    result = json.loads((HERE / "result.json").read_text())
    package = HERE.parents[1] / "row_26/tagged_mass_response/strain_identification"
    arm = json.loads((package / "result.json").read_text())
    _, _, paths, vectors, action, stocks, contacts = ingredients()
    # The original selector labels use breadth-first discovery by contact order.
    order = [stocks.index((0, 1))]
    for i in order:
        for _, permutation, _ in contacts:
            new = permutation[i]
            if new not in order:
                order.append(new)
    assert len(order) == 30
    populations = np.zeros((2, 30))
    for row in arm["signed_selector"]:
        quota = float(Fraction(row["quota"]))
        setting = row["setting"]
        if isinstance(setting, int):
            amplitude = vectors[order[setting]]
        else:
            edge, i, j, sign = setting
            assert contacts[edge][1][order[i]] == order[j]
            amplitude = (vectors[order[i]] + sign * vectors[order[j]]) / np.sqrt(2)
        populations[int(quota < 0)] += abs(quota) * amplitude**2
    assert np.max(abs(populations.sum(axis=1) - 1)) < 1e-14
    plus, minus = populations
    d = plus - minus
    levels = (vectors.T @ action @ vectors).diagonal() / 18

    def entropy(x):
        return -x @ np.log(x)

    stationary = brentq(lambda t: -d @ np.log(minus + t * d), 0, 1)
    partner = brentq(lambda t: entropy(minus + t * d) - entropy(minus), stationary, 1)
    for key, value in [
        ("maximizing_plus_weight", stationary),
        ("second_equal_entropy_plus_weight", partner),
        ("energy_gap_at_equal_entropy_contact_units", partner * (levels @ d)),
        (
            "half_mixture_information_nats",
            entropy((plus + minus) / 2) - (entropy(plus) + entropy(minus)) / 2,
        ),
    ]:
        lo, hi = result[key]
        assert lo < value < hi

    # Trace out both central stocks and their signed flux; the four side fluxes
    # are functions of their local stocks on this tree.
    full = (vectors * d) @ vectors.T
    partial = {}
    charge = []
    for a, b in stocks:
        q = [1] * 6
        q[a], q[b] = 0, -3
        charge.append(tuple(q))
    inside = [(q[:2], 1 + q[0] + q[2] + q[3]) for q in charge]
    for i, q in enumerate(charge):
        for j, r in enumerate(charge):
            if inside[i] == inside[j]:
                key = (q[2:], r[2:])
                partial[key] = partial.get(key, 0) + full[i, j]
    assert max(abs(x) for x in partial.values()) < 1e-13

    detector = paths[2]
    bins = sorted(set(detector))
    binning = np.array([[x == k for x in detector] for k in bins])
    effects = []
    for k in (0, 2, 3):
        _, perm, square = contacts[k]
        V = vectors.copy()
        for i, j in enumerate(perm):
            if i >= j:
                continue
            bias = (square[i] - square[j]) / 2
            mirror = np.array([[bias, -9], [-9, -bias]]) / np.hypot(bias, 9)
            V[[i, j]] = mirror @ vectors[[i, j]]
        effects.extend(binning @ ((V**2 + vectors**2) / 2))
    assert np.linalg.matrix_rank(effects) == 30

    observed = result["mixed_source_receiver"]
    scores = []
    for k in bins:
        values = {inside[i][1] ** 2 for i in range(30) if detector[i] == k}
        assert len(values) == 1
        scores.append(values.pop())
    assert scores == observed["squared_flux_scores"]
    bin_probs = binning @ (vectors**2)
    assert abs(scores @ bin_probs @ d / 18 - levels @ d) < 1e-12
    t = float(Fraction(observed["plus_weight"]))
    lo, hi = observed["ideal_entropy_difference_nats"]
    assert lo < entropy(minus + t * d) - entropy(minus) < hi
    n = observed["draws_per_arm"]
    empirical = np.diff(observed["mixed_and_minus_counts"], axis=0).ravel() / (-n)
    estimate = empirical @ scores / 18
    assert observed["measured"][0] < estimate < observed["measured"][1]
    assert (
        0 < observed["interval_99"][0] < t * (levels @ d) < observed["interval_99"][1]
    )
    print(
        "Rebuilt joint holder equality, exterior rank 30, entropy turning point and finite bank scores."
    )


if __name__ == "__main__":
    check()
