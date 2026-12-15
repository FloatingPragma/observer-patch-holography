"""Measure opposite line weights from a single electric report after release."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

from . import action_gaps as g

OUT = Path(__file__).with_suffix(".json")
LINES = ((20, 25, 0.3527222472), (20, 26, 0.4319953285), (25, 26, 0.0792730813))


def apparatus():
    source, f, mirror, _, _ = g.edge.apparatus()
    w, u = g.edge.spectrum(f)
    h = g.scores(source)[0]
    x = np.array(source.fluxes).T[source.edges.index(g.edge.p.EDGES[1])] / 3
    assert np.linalg.norm(h * (x[:, None] - x)) < 1e-12
    return h, x, w, u, mirror


def first_scores(rho, x):
    """Randomized signed binary read, opposite pulses and masked pulses."""
    signed = np.zeros_like(rho)
    for sign in (-1, 1):
        yes = x == sign
        for result, accepted in ((1, yes), (-1, ~yes)):
            signed += 0.5 * sign * result * rho * np.outer(accepted, accepted)
    kick = np.exp(-0.5j * x)
    plus = kick[:, None] * rho * kick.conj()
    minus = kick.conj()[:, None] * rho * kick
    pulse = (plus - minus) / 2
    masked = pulse * ((x == 0)[:, None] == (x == 0))
    return np.stack([signed, pulse, masked])


def read(initial, x, w, u):
    """Randomize the wait before sampling, then resolve all three returns."""
    rho = g.waiting(w, u, initial)
    scores = u.conj().T @ first_scores(rho, x) @ u
    terminal = u.conj().T @ (x[:, None] * u)
    gap = w[None, :] - w[:, None]
    records = []
    for _, _, centre in LINES:
        window = g.edge.window(gap - centre) * terminal.T
        records.append(np.sum(window * scores, axis=(1, 2)))
    return np.array(records)


def invert(records):
    symmetric, raw, masked = records.T
    derivative = (raw - masked) / np.sin(0.5) + 2 * masked / np.sin(1)
    return np.stack(
        [symmetric - 0.5j * derivative, symmetric + 0.5j * derivative], axis=1
    )


def ratios(records):
    forward, reverse = abs(invert(records)).T
    return np.log(forward / reverse)


def report():
    h, x, w, u, mirror = apparatus()

    def trial(beta):
        # Retain exp(-beta*initial price) as a score, without normalization.
        return read(expm(-beta * h) / len(x), x, w, u)

    def prediction(beta):
        a, b, _ = ratios(trial(beta))
        return float(b - a)

    cross = brentq(prediction, 1, 4, xtol=1e-11)
    rows = []
    for beta in (0, 1, 4, cross):
        records = trial(beta)
        logs = ratios(records)
        rows.append(
            dict(
                price_weight=beta,
                readings=g.edge.encode(records),
                opposite_weights=abs(invert(records)).tolist(),
                log_ratios=logs.tolist(),
                last_prediction=float(logs[1] - logs[0]),
            )
        )
    base = invert(trial(0))
    # A second scoring of the same trials, with their initial price in the numerator.
    mean_price = (invert(read(h / len(x), x, w, u)) / base).real
    # Score 1 on the unique least A price, 0 on the rest. No division by the yield.
    prices, v = np.linalg.eigh(h)
    ground = np.outer(v[:, 0], v[:, 0].conj()) / len(x)
    sharp = read(ground, x, w, u)
    # Positive control with externally assigned mode populations.
    control = []
    for beta in (0.5, 1.0):
        probs = np.exp(-beta * w)
        rho = (u * probs) @ u.conj().T / probs.sum()
        control.append(dict(beta=beta, log_ratios=ratios(read(rho, x, w, u)).tolist()))
    return dict(
        scope="Two charged lowers. Supplied price weights and controls. No absolute energy.",
        manifest_sha256=g.edge.p.c.waves.step.PIN,
        holders=g.edge.p.PATH,
        port=g.edge.p.EDGES[1],
        modes=[20, 25, 26],
        reflection=np.diag(u.conj().T @ u[mirror])[[20, 25, 26]].real.round().tolist(),
        lines=LINES,
        n_uniform=[g.edge.REPEATS, g.edge.M],
        initial_price_means=mean_price.tolist(),
        weights=rows,
        sharp_lowest=dict(
            price=float(prices[0]),
            readings=g.edge.encode(sharp),
            log_ratios=ratios(sharp).tolist(),
            conditional=abs(invert(sharp) / base).tolist(),
        ),
        phase_control=control,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
