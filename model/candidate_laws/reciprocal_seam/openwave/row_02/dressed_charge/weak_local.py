"""Localize a stopped column, test its orbital correlation and reverse the measurement."""

import json
from math import expm1, log, pi, sqrt
from pathlib import Path

import numpy as np

from . import weak_rest as rest

SEED = 79044661258171
TRIALS = 2**62
INSIDE = np.diag((rest.Q == 1).astype(float))
OUTSIDE = np.eye(4)-INSIDE
# Rows label (same +, same -, different +, different -) in the two Z slots.
BELL = np.array([[1, 0, 0, 1], [1, 0, 0, -1], [0, 1, 1, 0], [0, 1, -1, 0]])/sqrt(2)


def records():
    return json.loads(Path(rest.__file__).with_suffix(".json").read_bytes())


def receive():
    """Only the first 34 exposures. No generator step enters the calibration."""
    t = rest.t
    book = t.u.book()
    basis, spin = t.u.frame()
    slots = t.selection(book)
    matrix, = t.t.r.propagate(book, basis, slots, True, waits=[34], side=0)
    return matrix@t.u.launch(spin)


def correction(projector, flag):
    """The measured plane alone sets both conditional unitaries."""
    rate = float(np.trace(projector@flag).real/2)
    if rate <= 0:
        raise ValueError("Absent flag")
    unitary = (projector+flag-np.eye(4))/sqrt(rate)
    if np.linalg.norm(unitary.conj().T@unitary-np.eye(4)) > 1e-11:
        raise ValueError("The flag distinguishes input directions")
    return rate, unitary


def interval(k, n):
    if not 0 <= k <= n or n == 0:
        raise ValueError("Invalid trial counts")
    if k == 0:
        return [0., -expm1(log(.01/8192)/n)]
    error = sqrt(log(8192/.01)/(2*n))
    return [max(0., k/n-error), min(1., k/n+error)]


def prediction(current, rate, delta):
    """Predict the fresh R antisymmetric probability from single-copy R records."""
    z = np.asarray(current)[:, 1:]
    n = z.sum(axis=1)
    v = np.linalg.norm((z@[-1, -1, 1, 1])/n)
    d = sqrt(3)*rest.t.error(min(n))
    if rate <= delta:
        raise ValueError("Unresolved localization")
    radius = (2*v*d+d*d)/4+2*delta*(1+1/sqrt(rate-delta))
    return rest.t.interval((1-v*v)/4, radius)


def paired(rng, chance):
    """Two independent releases. Keep neither, second only, first only, both."""
    first = int(rng.binomial(TRIALS, chance))
    second = int(rng.binomial(TRIALS-first, chance))
    both = int(rng.binomial(first, chance))
    return [TRIALS-first-second, second, first-both, both]


def joint(y, control):
    """Local Bell comparisons on two replicas. A labels rows and R columns."""
    def measure(a, b):
        return abs(BELL@np.kron(a, b)@BELL.T)**2

    if control == "coherent":
        return measure(y, y)
    if control == "marked":
        choices = [np.diag(row)@y for row in np.eye(2)]
        return sum(measure(a, b) for a in choices for b in choices)
    if control in ("fixed", "independent"):
        # R entangled solely with a hidden degree. Either pin the orbital
        # or give it the same reduced table as the coherent source.
        def marginal(m):
            return np.diag(BELL@np.kron(m, m)@BELL.T).real

        slot = np.diag([1., 0.]) if control == "fixed" else y@y.conj().T
        return np.outer(marginal(slot), marginal(y.T@y.conj()))
    raise ValueError("Unknown carrier comparison")


def local(rng, chance, y, control):
    arrivals = paired(rng, chance)
    part = y[1:3]
    p = float(np.linalg.norm(part)**2)
    sites = rng.multinomial(arrivals[-1], [(1-p)**2, p*(1-p), p*(1-p), p*p])
    probs = joint(part/sqrt(p), control)
    if abs(probs.sum()-1) > 1e-12 or probs.min() < -1e-13:
        raise ArithmeticError("Incomplete paired reading")
    n = int(sites[-1])
    table = rng.multinomial(n, np.maximum(probs, 0.).ravel()).reshape(4, 4)
    mismatch = int(table[3, :3].sum()+table[:3, 3].sum())
    return dict(arrivals=arrivals, sites=sites.tolist(), bell=table.tolist(),
                at_a=interval(int(sites[2]+sites[3]), arrivals[-1]),
                reference=interval(int(table[:, 3].sum()), n),
                equal_slot=interval(int(table[:2, 3].sum()), int(table[:2].sum())),
                mismatch=interval(mismatch, n))


def recover(rng, chance, y, projector):
    """Compare one restored column with an untouched copy, including both references."""
    arrivals = paired(rng, chance)
    yes = int(rng.binomial(arrivals[-1], float(np.linalg.norm(INSIDE@y)**2)))
    rows = []
    for flag, n in ((INSIDE, yes), (OUTSIDE, arrivals[-1]-yes)):
        _, w = correction(projector, flag)
        returned = w@flag@y
        both = np.outer(returned.ravel()/np.linalg.norm(returned), y.ravel())
        odd = float(np.linalg.norm(both-both.T)**2/4)
        k = int(rng.binomial(n, odd))
        rows.append([n-k, k])
    return dict(arrivals=arrivals, flags=rows,
                mismatch=interval(sum(row[1] for row in rows), arrivals[-1]))


def report(incoming, data):
    if data["trials"] != rest.t.TRIALS:
        raise ValueError("Check calibration denominator")
    p, delta = rest.support(data["calibration"])
    chance = float(np.linalg.norm(incoming)**2)
    if not 0 < chance <= 1:
        raise ValueError("Check first flag")
    x = incoming/sqrt(chance)
    rng = np.random.default_rng(SEED)
    result = dict(seed=SEED, pairs=TRIALS, delta=delta,
                  unstopped=local(rng, chance, x, "coherent"))
    for name, angle in (("sixth", pi/6), ("quarter", pi/4)):
        v = rest.align(p, angle)[0]
        fitted = v@p@v.conj().T
        rate, _ = correction(fitted, INSIDE)
        y = v@x
        item = dict(predicted_a=rest.t.interval(rate, delta),
                    predicted_reference=prediction(data[name]["current"], rate, delta),
                    restored=recover(rng, chance, y, fitted))
        for mode in ("coherent", "independent", "marked", "fixed"):
            item[mode] = local(rng, chance, y, mode)
        result[name] = item
    return result


if __name__ == "__main__":
    print(json.dumps(report(receive(), records()), allow_nan=False, indent=2))
