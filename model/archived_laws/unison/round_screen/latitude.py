"""Finite cylinder tests of the two equatorial readings. See LATITUDE.md."""

from functools import lru_cache
from itertools import product
from math import comb, pi

import numpy as np
from numpy.polynomial.legendre import legmul
from scipy.special import eval_gegenbauer

LIMIT = 4
LINES = tuple((n, ell) for n in range(LIMIT + 1) for ell in range(n % 2, n + 1, 2))
VIEWS = ((0, pi / 6), (pi / 6, pi / 6), (pi / 6, -pi / 6))


def _radial(n, ell, angle):
    """Regular latitude profile with equatorial value or angular derivative one."""
    m = n - ell
    if m % 2:
        scale = 2 * (ell + 1) * eval_gegenbauer(m - 1, ell + 2, 0)
    else:
        scale = eval_gegenbauer(m, ell + 1, 0)
    return np.cos(angle) ** ell * eval_gegenbauer(m, ell + 1, np.sin(angle)) / scale


@lru_cache(maxsize=2)
def _table(order):
    """Angular coefficients of ordered tuples. Columns index (total, Legendre degree)."""
    modes = np.array(
        [t for t in product(range(LIMIT + 1), repeat=order) if sum(t) <= LIMIT]
    )
    weights = np.zeros((len(modes), len(LINES)))
    for row, t in enumerate(modes):
        # A = 4 D² and B = 128 π² D⁴ in units 1/(4π² R²) and 1/(4π² R⁴).
        coef = [1.0 if order == 2 else 2.0]
        for ell in t:
            coef = legmul(coef, [0.0] * ell + [1.0])
        for col, (n, ell) in enumerate(LINES):
            if n == sum(t):
                weights[row, col] = coef[ell]
    # A line n has bulk degree n. B line n has bulk degree n+1.
    latitude = np.zeros((len(LINES), len(VIEWS)))
    for row, (n, ell) in enumerate(LINES):
        degree = n + order // 2 - 1
        if degree <= LIMIT:
            for col, (a, b) in enumerate(VIEWS):
                latitude[row, col] = _radial(degree, ell, a) * _radial(degree, ell, b)
    _, groups = np.unique(np.sort(modes, axis=1), axis=0, return_inverse=True)
    return modes, weights, latitude, groups.ravel()


def _terms(powers, freq, order):
    modes, weights, latitude, groups = _table(order)
    # For each ordered mode tuple take all increasing block tuples. All mode
    # permutations occur with the same angular weight and the same total energy.
    terms = powers[:, modes[:, 0]]
    for i in range(1, order):
        terms = terms[:-1].cumsum(axis=0) * powers[i:, modes[:, i]]
    # Symmetrize before taking absolute values for the frequency error bound.
    ordered = terms.sum(axis=0) / comb(len(powers), order)
    amplitudes = (np.bincount(groups, weights=ordered) / np.bincount(groups))[groups]
    energy = freq[modes].sum(axis=1)
    assigned = modes.sum(axis=1) + order / 2
    supported = [energy[w > 0] for w in weights.T]
    exact = np.exp(-energy)
    nominal = np.exp(-assigned)
    retained = (modes != 0).all(axis=1)
    project = weights @ latitude
    return dict(
        value=amplitudes @ weights,
        ideal=weights.sum(axis=0),
        omitted=(amplitudes * retained) @ weights,
        ideal_omitted=retained @ weights,
        first=np.array([x.min() for x in supported]),
        last=np.array([x.max() for x in supported]),
        depth=(amplitudes * exact) @ project,
        depth_index=(amplitudes * nominal) @ project,
        depth_frequency_bound=np.abs(amplitudes * (exact - nominal)) @ np.abs(project),
        depth_without_zero=(amplitudes * retained * exact) @ project,
        ideal_depth=nominal @ project,
    )


def compare(powers, freq):
    """Return signed line tests and three predicted latitude pairs at s / R = 1.

    powers[b,ell] multiplies P_l in the elementary kernel in units 1/(4πR).
    freq[ell] is the corresponding supplied energy in units 1/R. Only ell=0…4 enter.
    """
    powers = np.asarray(powers, dtype=float)
    freq = np.asarray(freq, dtype=float)
    if (
        powers.ndim != 2
        or len(powers) < 4
        or powers.shape[1] <= LIMIT
        or freq.ndim != 1
        or len(freq) <= LIMIT
        or not np.isfinite(powers[:, : LIMIT + 1]).all()
        or not np.isfinite(freq[: LIMIT + 1]).all()
        or (freq[: LIMIT + 1] <= 0).any()
    ):
        raise ValueError(
            "need four independent blocks and five finite positive frequencies"
        )
    a = _terms(powers, freq, 2)
    b = _terms(powers, freq, 4)
    n, ell = np.array(LINES).T
    gain = (n + 1) * (n + 2) - ell * (ell + 1)
    prediction = gain * a["value"]
    omitted_gain = np.divide(
        b["ideal_omitted"],
        a["ideal_omitted"],
        out=np.zeros(len(n)),
        where=a["ideal_omitted"] > 0,
    )
    out = dict(
        alpha=a["value"],
        beta=b["value"],
        prediction=prediction,
        delta=b["value"] - prediction,
        double_delta=b["value"] - 2 * prediction,
        ideal_alpha=a["ideal"],
        ideal_beta=b["ideal"],
        alpha_without_zero=a["omitted"],
        beta_without_zero=b["omitted"],
        delta_without_zero=b["omitted"] - gain * a["omitted"],
        corrected_without_zero=b["omitted"] - omitted_gain * a["omitted"],
        alpha_energy_error=np.maximum(n + 1 - a["first"], a["last"] - n - 1),
        beta_energy_error=np.maximum(n + 2 - b["first"], b["last"] - n - 2),
        shift_error=np.maximum(b["last"] - a["first"] - 1, a["last"] + 1 - b["first"]),
    )
    for key in (
        "depth",
        "depth_index",
        "ideal_depth",
        "depth_frequency_bound",
        "depth_without_zero",
    ):
        out[key] = a[key] + b[key]
    return {key: value.tolist() for key, value in out.items()}
