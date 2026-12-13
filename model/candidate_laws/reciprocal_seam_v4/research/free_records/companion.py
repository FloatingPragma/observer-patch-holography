"""Compare the same ten-stock energy and terminal camera under each possible designation."""

from collections import defaultdict
from functools import cache

import numpy as np

from ..continuous_repair.law import Q
from ..tie_code.path import patterns
from .box import cli, hamiltonian, minimum, receipt


def names():
    groups = defaultdict(list)
    for p in (0, 1):
        for w, amp in patterns(p).items():
            for j in range(10):
                full = w[:j] + (4 + p,) + w[j:]
                groups[full].append((p, j, amp**2))
    return groups


@cache
def measured(n, w):
    seats, h = hamiltonian(n, w)
    price, z = minimum(h)
    return seats, price, z**2


def camera(w, j, sites, probability):
    # j designates an omitted companion, including if geometrically adjacent.
    keep = np.delete(np.arange(10), j)
    ninth = sites[:, keep]
    near = np.abs(ninth - ninth[:, 4, None]) <= 1
    q = np.array([Q[w[a]] for a in keep]) / 3
    core = float(probability @ (near @ q))
    return core


def run(mounted=False, n=14):
    groups = names()
    aliases = [w for w, ways in groups.items() if len({p for p, _, _ in ways}) > 1]
    shape = (2, 10)
    price, core, count, shared = (np.zeros(shape) for _ in range(4))
    example = None
    for w, ways in sorted(groups.items()):
        assert tuple(w.count(i) for i in (1, 4, 5)) == (6, 2, 2)
        seats, e, probs = measured(n, w)
        for p, j, a in ways:
            price[p, j] += a * e
            core[p, j] += a * camera(w, j, seats, probs)
            count[p, j] += a
            if w in aliases:
                shared[p, j] += a
                if example is None:
                    example = dict(full=list(w), names=[list(t) for t in ways], price=e)
    assert (count == 162).all()
    result = []
    for j in range(10):
        result.append(
            dict(
                companion_rank=j + 1,
                mean_price=(price[:, j] / 162).tolist(),
                neutral_minus_positive=float((price[0, j] - price[1, j]) / 162),
                core_e=(core[:, j] / 162).tolist(),
                also_other_name_weight=shared[:, j].astype(int).tolist(),
            )
        )
    return dict(
        path=receipt(mounted, 208, n),
        total_words=len(groups),
        ambiguous=len(aliases),
        common_orders=example,
        denominator=162,
        placements=result,
    )


if __name__ == "__main__":
    cli(run, __file__)
