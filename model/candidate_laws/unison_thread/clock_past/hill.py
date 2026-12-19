"""Try replacing each one of six sources by the best alternative in the panel."""

import json
import sys
import numpy as np

from . import mixed, dimension, order


def replacements(mask, chosen):
    """Number of nonempty query classes after adding any one source."""
    base = (mask[chosen].astype(np.int16).T @ (1 << np.arange(5))).astype(int)
    base[chosen] = 32
    sort = base.argsort()
    ends = np.bincount(base, minlength=33).cumsum()
    score = np.zeros(len(mask), np.int16)
    for start, end in zip([0, *ends[:31]], ends[:32]):
        if start == end:
            continue
        ids = sort[start:end]
        any_yes = mask[ids].any(axis=0)
        # Suppress a self-miss for a candidate inside this group.
        any_no = ~mask[ids].all(axis=0)
        any_no[ids] = mask[np.ix_(ids, ids)].sum(axis=0) < len(ids) - 1
        score += any_yes.astype(np.int16) + any_no
    score[chosen] = -1
    return score


def maximize(rel, starts, verbose):
    mask = np.ascontiguousarray(rel | rel.T)
    rng = np.random.default_rng(166307)
    best = 0
    for trial in range(starts):
        ids = rng.choice(len(mask), 6, replace=False)
        for step in range(48):
            i = step % 6
            rest = np.delete(ids, i)
            scores = replacements(mask, rest)
            top = int(max(scores.max(), 0))
            ids[i] = rng.choice(np.flatnonzero(scores == top))
            if top > best:
                best, chosen = top, ids.copy()
                if verbose:
                    print(
                        trial, step, best, chosen.tolist(), file=sys.stderr, flush=True
                    )
            if best == 64:
                return trial + 1, best, chosen
    return starts, best, chosen


def report(mode, starts, verbose=False):
    info, data, _ = order.packet()
    events, rel = mixed.panel(info, data, mode)
    count, best, ids = maximize(rel, starts, verbose)
    base = ((rel | rel.T)[ids].astype(np.int16).T @ (1 << np.arange(6))).astype(int)
    base[ids] = 64
    queries, picked = np.unique(base, return_index=True)
    if len(queries) != best + 1 or queries[-1] != 64:
        raise ValueError("wrong count")
    points = [events[i] for i in np.r_[ids, picked[:-1]]]
    graph = mixed.check(info, data, mode, points)
    np.testing.assert_array_equal(
        graph, rel[np.ix_(np.r_[ids, picked[:-1]], np.r_[ids, picked[:-1]])]
    )
    if best == 64:
        dimension.validate(graph, 6)
    return dict(
        mode=mode,
        panel=len(events),
        starts=starts,
        used=count,
        score=best,
        ids=ids.tolist(),
        missing=sorted(set(range(64)) - set(queries)),
        events=[[t, h, int(data["sign"][t - 1, h])] for t, h in points],
        directed=int(graph.sum()),
    )


if __name__ == "__main__":
    print(json.dumps(report(sys.argv[1], int(sys.argv[2]), True), indent=1))
