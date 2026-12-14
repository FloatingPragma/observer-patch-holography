"""Predict an independent fork sign from the charge clock of a matched preparation."""

import numpy as np
from scipy.linalg import expm

from . import fork, gap
from .formation_meter import signs
from .gap_meter import LAG, REPEATS, bounds, iv, gap as read_gap

SWAP_BE = (1, 0, 3, 0, 1)
PHASES = np.array([1, -1, -1j, 1j])


def route(s, v, edges):
    for e in edges:
        v = v[s.swaps[e]]
    return v


def instrument(s, neutral=True):
    contact = expm(-1j*s._generator([0]))
    h = s._generator([2, 3])
    if not neutral:
        # Change only equal-charge exchanges, keeping their electric writes.
        for e in (2, 3):
            for i, j in enumerate(s.swaps[e]):
                if i != j and s.fluxes[i][e] == s.fluxes[j][e]:
                    h[i, i] -= fork.RATE
                    h[i, j] += fork.RATE
    step = expm(-1j*h)
    yes = np.array([w[s.owners.index(fork.A)] == 5 for w in s.words])

    def ask(states, phase=1):
        a = contact[yes][:, ~yes] @ states[~yes]
        b = contact[yes][:, yes] @ states[yes]
        return np.sum(abs(a[..., None]+b[..., None]*(phase*PHASES))**2, axis=0)

    return contact, step, ask


def delayed(step, ask, launched):
    """The odd run uses a quarter-turn reference on each delay count."""
    weights = np.ones(1)
    for _ in range(REPEATS):
        weights = np.convolve(weights, np.full(4, .25))
    result = []
    for offset in (0, 1, LAG):
        v = np.linalg.matrix_power(step, offset) @ launched
        total = np.zeros((2, 4))
        for t, p in enumerate(weights):
            pulse = np.array([[1], [(-1j)**((offset+t) % 4)]])
            total += p*ask(v, pulse)
            v = step @ v
        result.append(total)
    return np.round(result, 10).transpose(1, 0, 2)


def records(s, inputs):
    """Present AB at the fork, then the same seats at AE for the clock."""
    contact, step, ask = instrument(s)
    _, control, _ = instrument(s, neutral=False)
    initial = np.column_stack([route(s, v, SWAP_BE) for v in inputs.values()])
    launched = contact @ initial
    short = np.round(ask(step @ launched), 10)
    changed = np.round(ask(control @ launched), 10)
    even, odd = delayed(step, ask, launched[:, :2])
    return short, changed, even, odd


def from_charge(rows):
    z = signs(rows, len(rows))
    if abs(z[0]) < .46:
        raise ValueError("Missing even return")
    ratio = z/z[0]
    if np.max(abs(ratio.real+ratio.imag-1)) > 4e-8:
        raise ValueError("Clock fails the two-sector relation")
    return ratio.real-ratio.imag


def panel(links, f):
    pair = fork.prepare(links, f, -3-f)
    s = fork.with_upper(pair, f)
    gates = fork.turns(s)
    plus = fork.neutral_source(s, -1j)
    minus = fork.neutral_source(s, 1j)
    inputs = dict(even=plus, odd=minus, quarter=fork.neutral_source(s, 1),
                  sharp=s.launch(), AE=route(s, minus, SWAP_BE),
                  BE=route(s, minus, (3,)))
    short, changed, even, odd = records(s, inputs)
    forecast = from_charge(short)
    reference = fork.prediction(pair.fluxes[0])
    rows = []
    for i, (name, v) in enumerate(inputs.items()):
        rates = np.round(fork.rates(s, gates, source=v), 10)
        value = fork.harmonic(rates)/reference
        assert abs(value.imag) < 1.31e-7
        rows.append(dict(input=name, charge=short[i].tolist(), predicted=round(float(forecast[i]), 10),
                         fork=rates.tolist(), observed=round(float(value.real), 10),
                         neutral_off=changed[i].tolist()))
    return dict(field=f, rows=rows, even=even.tolist(), odd_demodulated=odd.tolist(),
                even_gap=bounds(read_gap(even)), odd_gap=bounds(read_gap(odd)+iv.pi/2))


def read(mounted=False):
    links = fork.m.waves.wiring(mounted)
    return dict(release=fork.m.step.s.RELEASE, manifest_sha256=fork.m.step.PIN,
                archive_sha256=fork.m.step.DIGEST, level=4, seed=fork.m.step.s.SEED,
                holders=[fork.D, fork.C, fork.A, fork.E], neutral_source=fork.B,
                panels=[panel(links, f) for f in gap.FIELDS], electron_rest_energy=None)


if __name__ == "__main__":
    fork.cli(read, __file__)
