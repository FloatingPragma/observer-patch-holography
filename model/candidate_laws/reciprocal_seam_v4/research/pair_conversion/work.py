"""Filter a side contact by measured frequencies and compare its mean work."""

from itertools import product

import numpy as np
from scipy.linalg import expm

from . import contact as c
from . import meter


def filter_outputs(frequencies, gain=c.RATE):
    """Three supplied coherent arm comparisons. Keep all eight sign records."""
    step = expm(-1j * meter.STEP * c.side(gain))
    arms = {(): c.EMPTY}
    for line in frequencies[1:]:
        phase = np.exp(-1j * line * meter.STEP)
        arms = {history + (s,): (step @ v + s * phase * v) / 2
                for history, v in arms.items() for s in (-1, 1)}
    return arms


def observe(v):
    """Separate sign and electric banks on equal inputs, including the null sign."""
    weight = float(np.vdot(v, v).real)
    if not weight:
        raise ValueError("The chosen sign record never occurs")
    u = v / np.sqrt(weight)
    plus, minus = [float(abs((c.EMPTY + s*c.PAIR) @ u)**2 / 2) for s in (1, -1)]
    links = {int(q): float(np.sum(abs(u[c.Q == q])**2)) for q in np.unique(c.Q)}
    return dict(weight=weight, signs=(plus, minus, 1-plus-minus), links=links,
                blank=float(abs(u[0])**2))


def account(report, gain=c.RATE):
    plus, minus, _ = report["signs"]
    field = sum(c.price(q)*p for q, p in report["links"].items())
    return field, -gain * (plus - minus)


def work(frequencies, gain=c.RATE):
    outputs = filter_outputs(frequencies, gain)
    records = {key: observe(v) for key, v in outputs.items()}
    chosen = records[-1, -1, -1]
    field, conversion = account(chosen, gain)
    # A and B measure blank vs occupied on each station. The sign
    # coherence vanishes even on the trials where they decline to fire.
    success = chosen["blank"]**2
    fired = expm(2j * c.RATE * c.CONVERT) @ c.EMPTY
    fired_field, _ = account(observe(fired), gain)
    return dict(retained=chosen, field=field, conversion=conversion,
                preselection_mean=sum(row["weight"]*sum(account(row, gain))
                                      for row in records.values()),
                both_selected=chosen["weight"]**2, firing_given_selection=success,
                readout_cost=-2*conversion, pulse_cost=success*fired_field,
                selected_mean_change=success*fired_field - 2*conversion)


def explicit_change(frequencies):
    """Sum the four local projection outcomes on the 121 unblocked words."""
    v = filter_outputs(frequencies)[-1, -1, -1]
    v = v / np.linalg.norm(v)
    initial = np.kron(v, v)
    h = np.kron(c.side(), np.eye(c.N)) + np.kron(np.eye(c.N), c.side())
    before = np.vdot(initial, h @ initial).real
    branches = (c.EMPTY*v, (1-c.EMPTY)*v)
    after = 0.
    for i, j in product(range(2), repeat=2):
        x = np.kron(branches[i], branches[j])
        if i or j:
            after += np.vdot(x, h @ x).real
        else:
            # The full conversion puts equal weights on the ten blocked words.
            after += abs(x[0])**2 * sum(c.price(q) for q in c.Q[1:]) / 10
    return float(after - before)
