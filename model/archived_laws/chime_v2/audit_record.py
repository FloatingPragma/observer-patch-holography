"""Joint sampling of the pre-shift total occupation and Gaussian pointer results."""

import math
import numpy as np


def coefficients(fit):
    # G = whitened response Gram matrix. score is its adjoint on the innovation.
    g, rotation = np.linalg.eigh(fit["G"])
    if g.min() < -1e-8 or g.max() > 2 / 3 + 1e-8:
        raise ArithmeticError("inconsistent thermal sensitivity")
    rotated = np.einsum("nji,nj->ni", rotation, fit["score"])
    return g.ravel(), rotated.ravel() ** 2


def logpgf(z, g, r2):
    """Log E[z^J|reports]. Use analytic square roots from z=1."""
    q = np.asarray(z)[..., None] - 1
    den = 0.5 + (g - 0.5) * q
    return 0.5 * np.sum(-np.log(2 * den) + q * r2 / den, axis=-1)


def probabilities(g, r2, modulus):
    # Real characteristic function symmetry. Inversion gives the wrapped total.
    z = np.exp(2j * np.pi * np.arange(modulus // 2 + 1) / modulus)
    cf = np.empty(len(z), complex)
    for i in range(0, len(z), 128):
        sl = slice(i, i + 128)
        cf[sl] = np.exp(logpgf(z[sl], g, r2))
    prob = np.fft.irfft(cf.conj(), n=modulus)
    defect = float(-prob[prob < 0].sum())
    if abs(prob.sum() - 1) > 1e-8 or defect > 1e-8:
        raise ArithmeticError("unstable coefficient inversion")
    prob = prob.clip(min=0)
    return prob / prob.sum(), defect


def sample(fit, seed):
    n = len(fit["k"])
    modulus = 1 << (8 * n + 256 - 1).bit_length()
    g, r2 = coefficients(fit)
    prob, defect = probabilities(g, r2, modulus)
    j = int(np.random.default_rng(seed).choice(len(prob), p=prob))
    return dict(
        initial_total=j,
        sampler_seed=seed,
        modulus=modulus,
        unconditional_alias_log2_upper=n + modulus * math.log2(2 / 3),
        numerical_negative_mass=defect,
        posterior_mean=float(np.arange(len(prob)) @ prob),
        posterior_mode=int(prob.argmax()),
        conditional_probability=float(prob[j]),
    )


def hot_check(fit, hot):
    # The likelihood ratios include the zero mode. The omitted orthogonal
    # edge combinations are pure detector noise and cancel from both sides.
    n = len(fit["k"])
    g, r2 = coefficients(fit)
    z = math.sqrt(2.0)
    ratio = logpgf(z, g, r2) + n * math.log(2 - z)
    measured = hot["log_likelihood"] - fit["log_likelihood"]
    return dict(
        thermal_log_ratio=float(ratio),
        repeated_filter_log_ratio=measured,
        absolute_discrepancy=float(abs(ratio - measured)),
    )


def announce(log, number, ready=True, ranks=None):
    """Share preparation certificates before releasing the completed journals.

    The total is the one classical pointer of a non-demolition sum. Only its
    final value is read, at one custodian. A failed check remains visible.
    """
    links = log["neighbors"]
    ballots = log["ballots"] if ranks is None else ranks
    n = len(links)
    own = [1 << rank for rank in ballots]
    if len(own) != n or min(ballots) < 0 or max(ballots) >= n:
        raise ValueError("illegal priority digit")
    full = (1 << n) - 1
    totals = [int(number)] + [-1] * (n - 1)
    prepared = [bool(ready)] + [True] * (n - 1)
    # A set of ranks is complete iff all n stamps are distinct.
    for _ in range(log["flood"]["latest_seal_version"]):
        new = []
        reported = []
        valid = []
        for i, (a, b, c) in enumerate(links):
            new.append(own[i] | own[a] | own[b] | own[c])
            reported.append(max(totals[i], totals[a], totals[b], totals[c]))
            valid.append(prepared[i] and prepared[a] and prepared[b] and prepared[c])
        own, totals, prepared = new, reported, valid
    flags = [int(mask == full and ok) for mask, ok in zip(own, prepared)]
    if len(set(zip(flags, totals))) != 1 or totals[0] < 0:
        raise ArithmeticError("failure of settlement agreement")
    return dict(
        valid=flags[0],
        J=totals[0],
        received=n,
        versions=log["flood"]["latest_seal_version"],
    )


def small_control():
    """One oscillator, sharp x=0.71, compare to the Fock Hermite recurrence."""
    x = 0.71
    g = np.array([1 / 1.5, 0.0])
    r2 = np.array([(x / 1.5) ** 2, 0.0])
    p, _ = probabilities(g, r2, 256)
    # Hermite functions divided by the ground wave function.
    ratios = [1.0, math.sqrt(2) * x]
    for i in range(1, 127):
        ratios.append(
            (math.sqrt(2) * x * ratios[-1] - math.sqrt(i) * ratios[-2])
            / math.sqrt(i + 1)
        )
    raw = np.square(ratios) * np.exp2(-np.arange(len(ratios), dtype=float))
    expected = raw / sum(raw)
    return dict(
        max_deviation=float(abs(p[: len(raw)] - expected).max()),
        p_ground_given_reading=float(p[0]),
        independent_guess=0.5,
    )
