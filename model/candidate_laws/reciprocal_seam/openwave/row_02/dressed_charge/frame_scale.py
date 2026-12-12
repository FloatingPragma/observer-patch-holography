"""Parked-vs-open Ramsey readings and a held comparison against a neutral trimer."""

from functools import cache
import json
from math import asin, log, pi, sqrt

import numpy as np

from .phase_consistency import doubled_errors
from . import frame_escape as op

TRIMER = (1544, 3972, 3975)
SLOTS = (0, 2, 4, 6, 8)
WAITS = ((18, 3), (2, 2), (1, 1), (0, 0), (11, 3))
DELAYS = np.array([0]+[2**i for i in range(19)])
SHOTS = 2**15
PANELS = 288
EPS = sqrt(log(2*PANELS/.0075)/(2*SHOTS))
RADIUS = 2*sqrt(2)*EPS
CASES = dict(neutral=(0, True), single=(1, False), pair=(2, False),
             one_against=(1, True), two_against=(2, True))


def route(k, j):
    """Selector j visits path site 2j. All swaps and holds count one field step."""
    path, _, store = op.arms.copies()[k]
    a, b, c = path[:3]
    x, y = WAITS[j]
    steps = [(store[0], a), (a, b)]+x*[None]+[(b, c)]+y*[None]+[(c, b), (b, a)]
    steps += list(zip(path, path[1:SLOTS[j]+1]))
    if len(steps) > 27:
        raise ValueError("The route exceeds its common timing")
    # Prepare the selector, wait at storage, move, clear by a round trip on the path.
    return (None,)*(28-len(steps))+tuple(steps)+(None,)*25


@cache
def loading(k, neutral=False):
    """Replay the outward and return pulses, including the neutral substitution."""
    path, _, store = op.arms.copies()[k]
    word, f = (a.copy() for a in op.blank())
    if neutral:
        op.arms.book(word, f, *store[:2])
    before = word.copy(), f.copy()
    reference = sum(x*x for x in f.values())
    costs = []
    for j in range(5):
        pulses = route(k, j)
        value, pair = 0, []
        for commands in (pulses, (None,)+pulses[::-1]):
            spent = 0
            for edge in commands:
                if edge:
                    value += op.arms.book(word, f, *edge)
                spent += value
            pair.append(spent)
            if value != sum(x*x for x in f.values())-reference:
                raise ValueError("Inconsistent released field")
            if len(pair) == 1:
                if (word[path[SLOTS[j]]] != (4 if neutral else 5) or word[store[0]]
                        or sum(word[i] != 0 for i in path) != 1):
                    raise ValueError("The selector cannot be cleared")
        if (word, f) != before:
            raise ValueError("Storage did not recover its entire word and field")
        costs.append(tuple(pair))
    if len(set(costs)) != 1 or costs[0][0] != costs[0][1]:
        raise ValueError("The arm retained a phase mark")
    return tuple(costs)


def pulses(k, case):
    signs = np.array([1, -1, 1, -1, 1])
    if case == "uniform":
        signs = abs(signs)
    states = np.zeros((2, 10), dtype=complex)
    costs = np.array(loading(k, case == "upper"))
    states[:, SLOTS] = np.exp(-1j*costs.T/108)*signs/sqrt(5)
    return states


def contact(case, k=0):
    if case not in {"ordinary", "double", "contrast", "uniform", "upper", "recorded"}:
        raise ValueError("Unknown mobile release")
    h = op.hamiltonian(k, gain=2 if case == "double" else 1)
    if case == "contrast":
        h = h+np.diag(8*np.bincount(np.array(op.EDGES).ravel()))
    if case == "upper":
        h = h-np.diag(np.array(op.field(k))/36)
    return h


def evolve(h, v, times):
    levels, basis = np.linalg.eigh(h)
    return (np.exp(-1j*np.outer(times, levels)/3)*(basis.T@v)) @ basis.T


def neutral_modes():
    stocks, f = op.blank()
    if ([stocks[i] for i in TRIMER] != [4, 4, 0]
            or any(f[p] for p in zip(TRIMER, TRIMER[1:]))
            or set(TRIMER).intersection(sum(op.arms.support(), ())+op.exits())):
        raise ValueError("The neutral contacts are unavailable")
    d = np.diff(np.eye(3), axis=0)
    return d.T@d/2, np.ones(3)/sqrt(3), np.array([1., 0., -1.])/sqrt(2)


def records(copies, against, times=DELAYS, case="ordinary"):
    """Columns are closed plus, closed minus, other plus and other minus."""
    h, even, odd = neutral_modes()
    ref = odd if against else even
    a = evolve(h, ref, times) @ ref
    b = evolve(h, even, times) @ even
    for k in range(copies):
        if case in {"ordinary", "recorded"}:
            response = op.numerator(k, 1)@op.R
            np.testing.assert_array_equal(response, response[0]*op.R)
        start, receiver = pulses(k, case)
        b *= evolve(contact(case, k), start, times) @ receiver
    np.testing.assert_allclose(abs(a), 1., atol=1e-10, rtol=0)
    p = abs(b)**2
    if np.max(p) > 1+1e-9:
        raise ValueError("Noncontractive return")
    if case in {"ordinary", "recorded"}:
        # Exact return follows from the integer stationary check. Remove only
        # round-off in that case, keeping the computed interferometric phase.
        np.testing.assert_allclose(p, 1., atol=1e-10, rtol=0)
        p = np.ones_like(p)
    else:
        p = np.minimum(p, 1.)
    z = b*a.conj() if case != "recorded" else np.zeros_like(b)
    vis = np.column_stack((z.real, z.imag))
    lost = np.broadcast_to((1-p[:, None])/4, vis.shape)
    half = (1+p[:, None])/4
    return np.maximum(0., np.stack((half+vis/2, half-vis/2, lost, lost), axis=2))


def recover(counts):
    """Resolve the frequency in radians per comparison, with no supplied intercept."""
    if (counts.shape != (len(DELAYS), 2, 4) or not np.issubdtype(counts.dtype, np.integer)
            or np.any(counts < 0) or np.any(counts > SHOTS)
            or np.any(counts.sum(axis=2, dtype=np.int64) != SHOTS)):
        raise ValueError("Expected complete four-outcome counts")
    if np.any(counts[:, :, 2:]):
        raise ValueError("Storage lost a trial")
    xy = (counts[:, :, 0].astype(np.int64)-counts[:, :, 1].astype(np.int64))/SHOTS
    z = xy[:, 0]+1j*xy[:, 1]
    if np.max(abs(abs(z)-1)) > RADIUS:
        raise ValueError("A unit visibility is excluded")
    delta = 2*asin(RADIUS)
    errors = (-delta, delta)
    angle = 0.
    for n, x in zip(DELAYS[1:], -np.angle(z[1:]*z[0].conjugate()), strict=True):
        if n == 1 and abs(x)+delta >= pi:
            raise ValueError("The first reading crosses a phase cut")
        x += 2*pi*round((2*angle-x)/(2*pi))
        if n > 1:
            errors = doubled_errors(errors, x-2*angle, delta, "The doubled delays disagree")
        angle = x
    return tuple(float((angle+s*delta)/DELAYS[-1]) for s in (-1, 1))


def run():
    rng = np.random.default_rng(2026120113)
    samples, raw = {}, {}
    for key, setting in CASES.items():
        counts = rng.multinomial(SHOTS, records(*setting))
        samples[key] = counts.tolist()
        raw[key] = recover(counts)
    tick = tuple(-2*x for x in raw["neutral"][::-1])
    if tick[0] <= 0:
        raise ValueError("Unresolved neutral clock")
    estimates = {}
    for key, row in raw.items():
        if key == "neutral":
            continue
        ratios = [a/t for a in row for t in tick]
        estimates[key] = (min(ratios), max(ratios))
    predict = tuple(2*x for x in estimates["single"])

    # Independent records for a one-contact clock, exit, closure and lost phase.
    dimer = np.array([[1., -1.], [-1., 1.]])/2
    hand = evolve(dimer, [1., 0.], [1])[0]
    transfer = rng.binomial(SHOTS, abs(hand[1])**2)
    checks = {}
    for case in ("ordinary", "double", "contrast", "uniform", "upper"):
        start, receiver = pulses(0, case)
        final = evolve(contact(case), start, [12])[0]
        exit_p, closed = abs(final[9])**2, abs(receiver@final)**2
        checks[case] = dict(exit=float(exit_p), recovered=float(closed),
                            counts=rng.binomial(SHOTS, np.clip([exit_p, closed], 0, 1)).tolist())
    with_mark = rng.multinomial(SHOTS, records(1, False, case="recorded"))
    try:
        recover(with_mark)
    except ValueError as exc:
        refusal = str(exc)
    else:
        raise ArithmeticError("The clock accepted a copied path")
    if 2*(len(CASES)+1)*len(DELAYS)+2*len(checks)+1 > PANELS:
        raise ArithmeticError("Simultaneous count allowance exceeded")
    return dict(seed=2026120113, delays=DELAYS.tolist(), shots=SHOTS, bernoulli_error=EPS,
                neutral_transfer=transfer, tick=tick, estimates=estimates, predicted_pair=predict,
                controls=checks, dephased=refusal, counts=samples, dephased_counts=with_mark.tolist())


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
