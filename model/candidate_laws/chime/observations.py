"""Receiver 0. Decode full primary tapes and compress new trial reports by direction."""

from __future__ import annotations

import numpy as np

from .conditioning import check_width, condition, modes, release
from .memory import H, monitor


def responses(k, lag):
    o = np.ones_like(k)
    return release(o, 0 * o, k, lag), release(0 * o, o, k, lag)


def reports(tape, basis, means):
    k, V, _ = basis
    x, p = means
    lag = int(tape["lag"])
    early = tape["early"] @ V
    drive = tape["kick"] @ V
    late = tape["late"] @ V
    return np.array([early - x, drive, late - release(x, p, k, lag)])


def score(early, drive, late, u, v, cov):
    # Joint Gaussian likelihood conditional on the entire earlier record and kick.
    a, b, c = cov
    first = a + 0.5
    cross = a * u + c * v
    last = a * u**2 + (b + 0.5) * v**2 + 2 * u * v * c
    given = last - cross**2 / first
    z1 = early / np.sqrt(first)
    z2 = (late - v * drive - cross / first * early) / np.sqrt(given)
    loss = (z1 * z1 + z2 * z2 + np.log(first * given)) / 2
    return dict(
        nll_minus_constant=float(np.sum(loss)),
        late_rms_z=float(np.sqrt(np.mean(z2 * z2))),
        early_rms_z=float(np.sqrt(np.mean(z1 * z1))),
    )


def primary(log, tape, basis=None):
    if basis is None:
        basis = modes(log)
    k, V, B = basis
    means, cov, innov = condition(log, tape, basis)
    first, j, last = reports(tape, basis, means)
    lag = int(tape["lag"])
    u, v = responses(k, lag)
    w = np.sqrt(k * (1 - H**2 * k / 4))
    vacuum = (0.5 / w, 0.5 * w, 0.0)
    models = dict(
        learned=score(first, j, last, u, v, cov),
        vacuum=score(first, j, last, u, v, vacuum),
        independent=score(first, j, last, u, v, (0.5, 0.5, 0.0)),
        omit_kick=score(first, 0.0, last, u, v, cov),
        no_phase=score(
            first,
            j,
            tape["late"] @ V - means[0],
            np.ones_like(k),
            np.zeros_like(k),
            cov,
        ),
        omit_history=score(tape["early"] @ V, j, tape["late"] @ V, u, v, cov),
    )
    return dict(
        calculation=check_width(log, basis, cov),
        innovation_count=innov.size,
        innovation_rms=float(np.sqrt(np.mean(innov**2))),
        innovation_mean=float(np.mean(innov)),
        terminal_modes=len(k),
        lag=lag,
        terminal_scores=models,
    )


def followups(log, seed, count, basis):
    """Independent local circuits, with identical load transcripts and fresh meters.

    Only receiver 0's sufficient linear combinations are archived for the extra
    trials. Each round actually generates all reports. No sampling from an
    equilibrium spectrum. A replay uses the seed of each complete circuit.
    """
    packets = []
    for i in range(count):
        tape = monitor(log, seed + i)
        means, _, _ = condition(log, tape, basis)
        packets.append(reports(tape, basis, means))
    return np.array(packets)


def estimate(samples):
    return dict(
        mean=float(samples.mean()),
        se=float(samples.std(ddof=1) / np.sqrt(len(samples))),
    )


def analyze_trials(packets, basis, lag):
    """Trials are the independent units. No simulator integration variables enter."""
    k, V, _ = basis
    u, v = responses(k, lag)
    w = np.sqrt(k * (1 - H**2 * k / 4))
    first, j, last = packets.transpose(1, 0, 2)
    # Preassigned matched comparisons. The coefficients use only the graph
    # and the local phase setting. Endpoint values come from reported outcomes.
    fit = estimate((last * (j * v)).sum(1) / np.sum(v * v))
    freq = estimate(
        ((last - v * j) * first * (u / (2 * w))).sum(1) / np.sum((u / (2 * w)) ** 2)
    )
    # Controls on naive and physically distinct predictions.
    normal = score(first, j, last, u, v, (0.5 / w, 0.5 * w, 0.0))
    null = score(first, j, last, u, v, (0.5, 0.5, 0.0))
    frozen = score(
        first, j, last, np.ones_like(u), np.zeros_like(v), (0.5 / w, 0.5 * w, 0.0)
    )
    # A model-independent estimate for the lowest positive multiplet.
    band = k < k[0] * (1 + 1e-7)
    act = estimate((last[:, band] * j[:, band]).mean(1))
    sym = estimate((first[:, band] * last[:, band]).mean(1))
    return dict(
        circuits=len(first),
        lag=int(lag),
        response_ratio=fit,
        symmetrized_ratio=freq,
        low_band_rank=int(band.sum()),
        lowest_response=act,
        predicted_lowest_response=float(v[0]),
        lowest_symmetrized=sym,
        predicted_lowest_symmetrized=float(u[0] / (2 * w[0])),
        nll_per_mode_vs_vacuum={
            name: (res["nll_minus_constant"] - normal["nll_minus_constant"])
            / first.size
            for name, res in [("independent", null), ("frozen_residual", frozen)]
        },
    )


def wick(packets):
    """Same smeared linear reading, repeated across fresh circuits.

    Marginalize independent early meter noise by Hermite subtraction.
    The vacuum calibration uses the other half of the shots. Normal products
    at coincident weight test the channel identity, not their spatial spectra.
    """
    q = packets[:, 0, :3]
    n = len(q) // 2
    base = np.mean(q[:n] ** 2) - 0.5
    x = q[n:]

    def hermite(degree):
        a, b = np.ones_like(x), x
        for i in range(1, degree):
            a, b = b, x * b - i * 0.5 * a
        return b

    m2, m4, m6, m8 = (hermite(i) for i in (2, 4, 6, 8))
    aa = 2 * (m4 - 2 * base * m2 + base**2)
    bb = (16 * np.pi**2 / 3) * (
        m8 - 12 * base * m6 + 42 * base**2 * m4 - 36 * base**3 * m2 + 9 * base**4
    )
    ab = (
        np.sqrt(2)
        * (4 * np.pi / np.sqrt(3))
        * (m6 - 7 * base * m4 + 9 * base**2 * m2 - 3 * base**3)
    )
    return dict(
        calibration_variance=float(base),
        tests=len(x),
        alpha=estimate(aa.mean(1)),
        beta=estimate(bb.mean(1)),
        mixed=estimate(ab.mean(1)),
        predicted_alpha=float(4 * base**2),
        predicted_beta=float(128 * np.pi**2 * base**4),
    )
