"""Read the clock step and predict a withheld price using paid receipts."""

import json
from math import exp, log, pi, sqrt
from pathlib import Path

import numpy as np

from . import phase, prediction as theory
from .read import DELAYS, OFFSET, count, extra_count

RESULT = Path(__file__).with_name("work.json")


def sheet(**settings):
    return np.array([[theory.forecast(n, d, **settings) for d in DELAYS] for n in range(3)])


def log_score(counts, prob):
    return float((counts * np.log(prob)).sum())


def phase_set(counts, delays):
    """Cover every step whose likelihood is at least 1/100 of the fixed prediction."""
    cells = 65536
    h = pi / cells
    steps = (2 * np.arange(cells) + 1) * h
    score = np.zeros(cells)
    slope = np.zeros(cells)
    bound = np.zeros(cells)
    for j, d in enumerate(delays):
        phase = np.exp(1j * (d + 1) * steps)
        for n in range(3):
            base, cross = theory.components(n, d)
            for k, number in enumerate(counts[n, j, :3]):
                wave = phase * cross[k]
                p = base[k] + wave.real
                assert base[k] > abs(cross[k])
                nominal = base[k] + (cross[k] * np.exp(1j * (d + 1) * theory.BETA)).real
                score += number * np.log(p / nominal)
                slope -= number * (d + 1) * wave.imag / p
                bound += number * (d + 1) ** 2 * abs(cross[k]) / p
    # log(1+x) <= x, with the sine-wave remainder bounded before taking logs.
    keep = score + h * abs(slope) + h**2 * bound / 2 >= -log(100) - 1e-8
    edges = np.flatnonzero(np.diff(np.r_[False, keep, False])).reshape(-1, 2)
    return dict(best_grid=float(steps[score.argmax()]), cover=(2 * h * edges).tolist())


def payment_forecast(train, test):
    """One predeclared contrast per delay, also pooled over the five delays."""
    factor = exp(theory.BETA / 2)
    out = []
    for group in [*range(len(DELAYS)), None]:
        x, y = (arm.sum(0) if group is None else arm[group] for arm in (train, test))
        predicted = factor * x[1:3].sum() / x.sum()
        actual = y[:2].sum() / y.sum()
        error = sqrt(log(1200) * (factor**2 / x.sum() + 1 / y.sum()) / 2)
        out.append([float(predicted), float(actual), error])
    return out


def evaluate():
    digest, counts, clocks, controls = count()
    extra_hash, extra = extra_count()
    train, test = counts.sum(1)
    nominal = sheet()
    held = np.array([[theory.held(p) for p in group] for group in nominal])
    fixed = log_score(train, nominal)
    score = log_score(test, held)
    # Allow arbitrary first receipts, sign dependence and any constant
    # second response for each of those groups, independent of delay.
    pooled = counts[1].sum(2, keepdims=True)
    constant = pooled / pooled.sum(-1, keepdims=True)

    def move_or_stay(table):
        return np.stack((table[..., :2].sum(-1), table[..., 2:].sum(-1)), axis=-1)

    binary = log_score(move_or_stay(test), move_or_stay(held))
    binary -= log_score(move_or_stay(counts[1]), move_or_stay(constant))
    # Calibration at fixed price and both detector types, before the second offer.
    paid = np.arange(3)
    predicted = np.exp(theory.BETA * (np.array([[0], [theory.GAMMA]]) - 3 - paid / 2))
    t = clocks.sum(0)
    observed = t[:, :, 0] / t.sum(-1)
    # An empirical calibration using only the first panel's upper hand.
    upper = clocks[0, 1, :, 0] / clocks[0, 1].sum(-1)
    rate = upper[1] / upper[2]
    empirical_move = rate * train[:, :, 1:3].sum() / train.sum()
    errors = np.sqrt(log(1200) / (2 * t.sum(-1)))
    ground = clocks[0, 0, :, 0] / clocks[0, 0].sum(-1)
    combined = np.concatenate((train, extra), axis=1)
    blind = phase.recover(combined, (*DELAYS, OFFSET), ground[2] / ground[0])
    direct = phase.moves(clocks[0], blind["step"], DELAYS)
    blind["held_move"] = direct[:, :, 0].tolist()
    blind["gain"] = log_score(move_or_stay(test), direct) - log_score(
        move_or_stay(counts[1]), move_or_stay(constant)
    )
    return dict(
        sha256=digest,
        delay=list(DELAYS),
        counts=counts.tolist(),
        control_wait_move=controls.tolist(),
        calibration_prediction=nominal.tolist(),
        held=held.tolist(),
        clock_counts=clocks.tolist(),
        clock_ready=observed.tolist(),
        clock_expected=predicted.tolist(),
        clock_slope=np.log(observed[:, 0] / observed[:, 2]).tolist(),
        clock_errors=errors.tolist(),
        empirical_move=float(empirical_move),
        from_records=blind,
        phase=phase_set(train, DELAYS),
        offset_sha256=extra_hash,
        offset_counts=extra[:, 0].tolist(),
        joint=phase_set(combined, (*DELAYS, OFFSET)),
        frozen_gain=fixed - log_score(train, sheet(step=0)),
        erased_gain=fixed - log_score(train, sheet(erased=True)),
        held_gain=score - log_score(counts[1], constant),
        binary_gain=binary,
        by_delay_and_total=payment_forecast(train.sum(0), test.sum(0)),
    )


if __name__ == "__main__":
    report = evaluate()
    RESULT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({k: report[k] for k in ("joint", "binary_gain", "empirical_move")}))
