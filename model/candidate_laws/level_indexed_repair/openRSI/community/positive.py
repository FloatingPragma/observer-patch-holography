"""Complete biased tables with a fixed calibration. Exact finite checks."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod


def choices(rows):
    return product(*(range(len(row)) for row in rows))


def marginal(rows, weights):
    return tuple(
        tuple(sum(w for s, w in weights.items() if s[x] == a) for a in range(len(row)))
        for x, row in enumerate(rows)
    )


def fill(rows, reserved):
    """Add the product of the remaining marginals, normalized to residual mass."""
    assert all(sum(row) == 1 and min(row) >= 0 for row in rows)
    used = marginal(rows, reserved)
    rest = tuple(
        tuple(a - b for a, b in zip(row, pay, strict=True))
        for row, pay in zip(rows, used, strict=True)
    )
    t = 1 - sum(reserved.values())
    assert all(min(row) >= 0 and sum(row) == t for row in rest)
    result = dict(reserved)
    if t:
        for s in choices(rows):
            extra = prod(rest[x][a] for x, a in enumerate(s)) / t ** (len(rows) - 1)
            result[s] = result.get(s, 0) + extra
    assert marginal(rows, result) == rows
    return {s: w for s, w in result.items() if w}


def calibration(rows):
    cap = {s: min(rows[x][a] for x, a in enumerate(s)) for s in choices(rows)}
    used = marginal(rows, cap)
    alpha = min(
        p / used[x][a] for x, row in enumerate(rows) for a, p in enumerate(row) if p
    )
    prior = fill(rows, {s: alpha * w for s, w in cap.items()})
    assert min(prior[s] / w for s, w in cap.items() if w) == alpha
    return cap, alpha, prior


def independent(priors):
    return {
        s: prod(p[t] for p, t in zip(priors, s, strict=True)) for s in product(*priors)
    }


def outcomes(weights, x):
    out = defaultdict(F)
    for s, w in weights.items():
        out[tuple(t[z] for t, z in zip(s, x, strict=True))] += w
    return dict(out)


def simulate(rows, targets, priors, eta):
    """targets[b][s] is the witnessed shared-local weight for strategy s and report b."""
    base = independent(priors)
    loads = defaultdict(F)
    for masses in targets.values():
        for s, w in masses.items():
            loads[s] += w
    assert sum(loads.values()) == 1
    assert all(eta * w <= base.get(s, 0) for s, w in loads.items())
    relay = {}
    for s, p in base.items():
        reports = {
            b: eta * weights[s] / p for b, weights in targets.items() if s in weights
        }
        reports[None] = 1 - sum(reports.values())
        assert min(reports.values()) >= 0
        relay[s] = reports
    for x in choices(rows):
        marginals = [dict(enumerate(r[z])) for r, z in zip(rows, x, strict=True)]
        outer = {a: w for a, w in independent(marginals).items() if w}
        assert outcomes(loads, x) == outer
        for b in (*targets, None):
            expected = outer if b is None else outcomes(targets[b], x)
            factor = 1 - eta if b is None else eta
            actual = outcomes(
                {s: w * relay[s][b] for s, w in base.items() if relay[s].get(b)}, x
            )
            assert actual == {a: factor * w for a, w in expected.items() if factor * w}


def challenges(rows):
    caps, alphas, fixed = zip(*(calibration(r) for r in rows), strict=True)
    rate = prod(alphas)
    # One two-label independent-source target for each joint strategy.
    for s in product(*fixed):
        priors = [fill(r, {t: c[t]}) for r, c, t in zip(rows, caps, s, strict=True)]
        weights = independent(priors)
        hit = weights.pop(s)
        assert hit == prod(c[t] for c, t in zip(caps, s, strict=True))
        simulate(rows, {1: {s: hit}, 0: weights}, fixed, rate)
    for trial in (fixed, [fill(r, {}) for r in rows]):
        ratios = [
            min(p[t] / w for t, w in c.items() if w)
            for p, c in zip(trial, caps, strict=True)
        ]
        assert all(a <= b for a, b in zip(ratios, alphas, strict=True))
    return rate


def rare(delta):
    # Charlie's responses agree across settings. Alice's coupling depends on Charlie.
    rows = (((delta, 1 - delta),) * 2, ((F(1, 2), F(1, 2)),) * 2)
    masses = {
        ((0, 0), (0, 0)): delta / 2,
        ((1, 1), (0, 0)): (1 - delta) / 2,
        ((0, 1), (1, 1)): delta / 2,
        ((1, 0), (1, 1)): delta / 2,
        ((1, 1), (1, 1)): (1 - 2 * delta) / 2,
    }
    assert challenges(rows) == F(1, 4)
    labels = {s: {s: w} for s, w in masses.items()}
    a, c = [calibration(r)[2] for r in rows]
    simulate(rows, labels, (a, c), F(1, 4))
    better = {(0, 0): F(1, 2), (1, 1): F(1, 2)}
    simulate(rows, labels, (a, better), F(1, 2))
    naive = fill(rows[0], {})
    assert naive[0, 0] == delta**2
    assert naive[0, 0] * better[0, 0] < masses[(0, 0), (0, 0)] / 4


def check():
    half = (F(1, 2), F(1, 2))
    skew = (F(1, 7), F(6, 7))
    rare(F(1, 10**6))
    assert challenges(((half, skew), (skew, half), (skew, skew))) == F(1, 8)
    assert challenges(((half, half, skew), ((F(0), F(1)), half))) == F(1, 4)
    # Different supports. The row with a rare outcome has the larger alphabet.
    odd = (F(1, 20), F(9, 20), F(1, 2))
    assert calibration((odd, half))[1] == F(1, 2)
    assert challenges(((odd, half), (skew, half))) == F(1, 4)
    print("All setting, outcome, report and failure cells agree in the finite tests.")
    print("Rare control. Fixed calibration 1/4. Table-dependent calibration 1/2.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
