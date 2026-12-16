"""Direct exchange reading by one holder on unrestricted neutral launches."""

from functools import cache
from itertools import combinations
import json
from pathlib import Path

from flint import fmpz_mat, nmod_mat
import numpy as np

from ..row_26.local_price import histories
from . import neutral_balance as n

OUT = Path(__file__).with_suffix(".json")
SITE = 3


def schedules(last=6, reads=4):
    for count in range(2, reads + 1):
        yield from combinations(range(last + 1), count)


def effects(site, times):
    rows = histories(site, times)
    return (rows + rows[::-1])[: len(rows) // 2]


def columns(ops):
    """Each relabelling-even Hermitian effect has two ten-dimensional blocks."""
    assert np.array_equal(ops, ops[:, ::-1, ::-1])
    assert np.array_equal(ops, ops.conj().transpose(0, 2, 1))
    left, right = ops[:, :10, :10], ops[:, :10, :9:-1]
    i, j = np.triu_indices(10)
    k, m = np.triu_indices(10, 1)
    x = np.hstack(
        [
            v
            for u in (left + right, left - right)
            for v in (u[:, i, j].real, u[:, k, m].imag)
        ]
    )
    x *= 2**16
    assert np.array_equal(x, np.rint(x))
    return fmpz_mat(x.astype(np.int64).tolist())


def matrix(site, last=6, reads=4):
    return columns(np.concatenate([effects(site, t) for t in schedules(last, reads)]))


def ranks(site, last, reads):
    a = matrix(site, last, reads)
    b = columns(n.Q[None])
    return [a.rank(), fmpz_mat(a.tolist() + b.tolist()).rank()]


def panel():
    """A sparse panel from dropping schedules, verified over the rationals."""
    for t in schedules():
        if len(t) == 2 and t not in ((1, 6), (3, 6)):
            continue
        if len(t) == 3 and (t[-1] != 6 or t in ((0, 5, 6), (1, 5, 6))):
            continue
        if t != (0, 1, 2, 3):
            yield t


@cache
def rule(full=False):
    times = list(schedules() if full else panel())
    a = columns(np.concatenate([effects(SITE, t) for t in times]))
    target = columns(n.Q[None]).transpose()
    gram = a.transpose() * a
    # Select columns only. Membership and all coefficients checked over Q.
    reduced, rank = nmod_mat(gram.tolist(), 10007).rref()
    pivots = [
        next(j for j, v in enumerate(row) if v) for row in reduced.tolist()[:rank]
    ]
    g = fmpz_mat([[gram[i, j] for j in pivots] for i in pivots])
    z = g.solve(fmpz_mat([[target[i, 0]] for i in pivots]))
    scores = fmpz_mat([[row[i] for i in pivots] for row in a.tolist()]) * z
    assert a.transpose() * scores == target
    values = iter(scores.entries())
    out = {t: tuple(next(values) for _ in range(2 ** (len(t) - 1))) for t in times}
    assert sum(max(v) - min(v) for v in out.values()) < (1724 if full else 1606)
    return out


def record(word, sign):
    a = n.ID[n.WORDS.index(tuple(map(int, word)))]
    v = (a + sign * n.swap(1) @ a) / np.sqrt(2)
    return v


def demo(sign):
    v = record("004044", sign)
    trials = []
    for t, weights in rule().items():
        p = (v.conj() @ effects(SITE, t) @ v).real
        trials.append(np.array(weights, float) @ p)

    def odd(k, u):
        return float(np.vdot(u, n.P[k] @ u).real)

    held = [2 * odd(0, v)]
    for a in (1, 3):
        for b in (a - 1, a + 1):
            held.append(odd(a, v) + 2 * odd(b, n.T[a] @ v))
    held.append(2 * odd(4, v))
    return dict(
        sign=sign, predicted=float(sum(trials)), held_sites=held, held=sum(held)
    )


def receipt():
    w = rule()
    return dict(
        rank_all_through_5=[ranks(i, 5, 6) for i in (1, 2, 3)],
        rank_three_through_6=[ranks(i, 6, 3) for i in (1, 2, 3)],
        rank_four_through_6=ranks(SITE, 6, 4),
        range_sum=float(sum(max(v) - min(v) for v in w.values())),
        trials=[demo(s) for s in (1, -1)],
        scores={"".join(map(str, t)): list(map(float, vals)) for t, vals in w.items()},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
