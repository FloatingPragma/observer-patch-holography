"""Replay both clocks with finite signed counts from the conditional arm law."""

from math import ceil, log, sqrt
import json

import numpy as np

from . import alignment as a, contact

SEED = 2026121501
LOG = log(2*65536/.01)


def error(trials):
    """Integer millionths, including conversion of the estimated contrast to this grid."""
    return ceil(10**6*sqrt(8*LOG/trials)+.5)


def observe(table, trials, rng):
    # Draw a uniform arm, multiply the signed yes/no answer by the arm
    # coefficient. The pooled sign is positive with probability 1/2+D/4.
    probability = .5+table/(4*10**6)
    positive = rng.binomial(trials, probability)
    empirical = np.rint((4*positive-2*trials)*(10**6/trials)).astype(np.int64)
    return empirical, positive


def candidates(empirical, origins, stride, width):
    _, excess = a.align(*a.windows(empirical, origins, stride), a.CHANNELS["both"])
    return [(a.OPTIONS[i], a.OPTIONS[j]) for i, j in np.argwhere(excess <= 3*width)]


def fits(empirical, origins, n, hypothesis, width):
    (x, v), (y, w) = hypothesis
    ia = a.START-origins[0]+x+v*n
    ib = a.START-origins[1]+y+w*n
    return (2*abs(empirical[0, ia]+empirical[1, a.START+n]+empirical[2, ib])
            <= a.TOL+3*width).all(axis=-1)


def score(empirical, origins, width):
    regular = candidates(empirical, origins, 1, width)
    slow = candidates(empirical, origins, 2, width)
    outcome = dict(regular=len(regular), slow=len(slow), held=None, extra=None)
    if len(regular) == 1:
        n = np.arange(a.TRAIN, a.TRAIN+a.HELD)
        passed = fits(empirical, origins, n, regular[0], width)
        outcome.update(held=int(passed.sum()), regular_fit=regular[0])
    if len(slow) >= 2 and all(v == w == 2 for (_, v), (_, w) in slow):
        left = empirical[0, a.START-origins[0]:]
        right = empirical[2, a.START-origins[1]:]
        # Never use the actual origin to discard a candidate with no prediction.
        if any(x+93 >= len(left) or y+93 >= len(right) for (x, _), (y, _) in slow):
            return outcome
        n, pred, gap = contact.choose(left, right, slow, width)
        obs = empirical[1, a.START+n]
        accept = (2*abs(pred-obs) <= a.TOL+3*width).all(axis=1)
        outcome.update(extra=n, gap_half_micro=gap, remaining=[
            slow[i] for i in np.flatnonzero(accept)])
    return outcome


def run(data, raw=False):
    base = a.run(data)
    rng = np.random.default_rng(SEED)
    margin = []
    summaries = []
    for trials in (2**36, 2**24):
        groups = []
        for entry, group in zip(base, data["groups"], strict=True):
            table = a.packets(group)
            allowance = contact.end_budget(table[0], table[2])
            # Gap and allowance in half-millionths. Each estimate may move
            # by the entire contact allowance, rounding and counting error.
            if trials == 2**36:
                margin.append(entry["regular"]["both"]["next_excess"]-6*allowance-max(a.TOL))
            empirical, positive = observe(table, trials, rng)
            scorecard = score(empirical, entry["offsets"], allowance+2*error(trials))
            if raw:
                scorecard.update(positive=positive.tolist())
            groups.append(scorecard)
        summaries.append(dict(trials=trials, accepted=trials*len(groups)*3*241*2,
                              error_micro=error(trials), groups=groups))
    ceiling = int((min(margin)-1)//12)
    if ceiling <= 1:
        raise ValueError("No uniform margin at full cadence")
    sufficient = ceil(8*10**12*LOG/(ceiling-.5)**2)
    return dict(max_error_micro=ceiling, sufficient=sufficient, panels=summaries)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    print(json.dumps(run(json.loads(a.TRACE.read_bytes()), parser.parse_args().raw),
                     indent=2, allow_nan=False))
