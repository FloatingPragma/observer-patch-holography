"""Independent checks of the marked-clock bound in PROOF.md.

The closed form is for all finite budgets. Only the numerical check
below fixes one spare half and one lower hand. Never use an eigenvalue
by itself as evidence that a detector sees the mode.
"""

import math
import numpy as np

from ..radar import generate
from . import renewal
from .reader import SOURCE, arms


def limit(halves):
    if not isinstance(halves, int) or halves < 0:
        raise ValueError("A nonnegative integer budget is required")
    return 26 if halves <= 1 else 129


def distance(z):
    return abs(z - np.clip(np.real(z), -59 / 110, 1))


def cycle(halves, angle):
    """Amplitude ceiling per cycle for a single pole, from the imaginary part."""
    if not 0 < angle <= math.pi / 2:
        raise ValueError("Use a positive step no larger than a quarter turn")
    return math.exp(-2 * math.pi * math.log1p(math.sin(angle) / limit(halves)) / angle)


def average(halves, angle, samples):
    if not 0 < angle <= math.pi or samples < 1:
        raise ValueError("A positive angle and length are required")
    return min(
        1.0, 2 * (1 + (1 + limit(halves)) / distance(np.exp(1j * angle))) / samples
    )


def marked(home, tick):
    """R in forward coordinates, per 1200 slots. Marginalize all 5-home outcomes.

    Sum the marked contacts from the actual offer table, without killing
    paths at the first return. The stock at h is unchanged by questions
    not involving h. Lower-hand columns have row-major ordering.
    """
    identities = np.eye(9)
    blocks, turns = renewal.instruments(SOURCE)
    d, q = (f[0] for f in blocks)
    out = np.zeros((180, 180), complex)
    idx = renewal.section
    entries, seats, _, _ = generate.table()
    offers = {}
    for k in np.flatnonzero((seats == home).any(axis=1)):
        op = entries[k]
        who = tuple(int(i) for i in seats[k] if i != 20)
        donor = who[op.choice] if op.kind == "reserve" else None
        key = op.kind, who, donor
        offers[key] = offers.get(key, 0) + 1
    assert sum(offers.values()) == 165
    for h in range(20):
        _, ready, wait = blocks[int(h == SOURCE)]

        def upper(j):
            return q if h == j else d

        for (kind, who, donor), weight in offers.items():
            base = identities
            if SOURCE in who:
                base = ready if tick and home == SOURCE else ready + wait
            if tick and home != SOURCE:
                base = upper(home) * base
            here = base
            if kind == "load" and SOURCE in who:
                partner = sum(who) - SOURCE
                here = here + upper(partner) * (turns[partner] - identities) @ ready
            elif donor == h:
                other = sum(who) - h
                move = (
                    ready * upper(sum(who) - SOURCE)
                    if SOURCE in who
                    else identities * (d * q)
                )
                here = here - move
                out[idx(other), idx(h)] += weight * move
            out[idx(h), idx(h)] += weight * here
    return out


def measure(home, tick):
    """Test the backward channel with both its stationary and mark weights."""
    r = marked(home, tick)
    killed, rho = renewal.system(SOURCE, False)
    f = np.linalg.solve((killed + r).conj().T, r.conj().T)
    # Product stationary weight at the initial mark. Upper hand factors
    # are invisible in this marginal. Condition only on the chosen mark.
    prior = np.tile(rho.real, 20) / 20
    weights = (r @ prior).reshape(20, 3, 3)
    probs = np.diagonal(weights, axis1=1, axis2=2).real.copy()
    probs /= probs.sum()
    trace = np.tile(np.eye(3).ravel(), 20)
    tau = (r @ prior) / (trace @ r @ prior)
    np.testing.assert_allclose(f @ trace, trace, rtol=0, atol=2e-13)
    np.testing.assert_allclose(tau.conj() @ f, tau.conj(), rtol=0, atol=2e-13)
    root = (probs[:, :, None] * probs[:, None, :]).ravel() ** 0.25
    k = (root[:, None] * f) / root[None, :]
    return k, tau, root


def audit(home, tick):
    k, tau, root = measure(home, tick)
    evals = np.linalg.eigvals(k)
    residual = distance(evals) - limit(1) * (1 - np.abs(evals))
    assert np.max(residual) < 1e-11
    assert np.linalg.norm(k, 2) < 1 + 2e-13
    eye = np.eye(180)
    for angle in (0.0625, 0.27, np.pi):
        z = np.exp(-1j * angle)
        gap = np.linalg.svd(eye - z * k, compute_uv=False)[-1]
        assert gap * (1 + (1 + limit(1)) / distance(z)) >= 1 - 1e-11
    # Is the half still here at the start of the next personal question?
    # Ignore all intervening records. Compare the probability conditioned
    # on the initial post-mark price with the stationary baseline.
    held = np.zeros(180)
    held[renewal.section(home)] = np.eye(3).ravel()
    weight = (tau * held).real
    initial = weight / weight.sum() / root
    v = root * held
    series = {}
    for n in range(65):
        if n in (0, 1, 16, 64):
            prob = initial @ v
            assert abs(prob.imag) < 1e-12
            series[n] = float(prob.real)
        v = k @ v
    oscillatory = evals[abs(evals.imag) > 1e-8]
    return series, float(np.max(abs(oscillatory)))


if __name__ == "__main__":
    for h in (0, 12, SOURCE):
        for tick in (False, True):
            print(h, "ready" if tick else "question", audit(h, tick))
    for halves in (1, 2):
        print("budget", halves, cycle(halves, 1 / 16), average(halves, 1 / 16, 65536))
