"""Compare separation work at fixed inventory, with the same measured transfers."""

from collections import Counter
from itertools import combinations

from ..free_records.box import cli
from ..tie_code.path import path
from ..tie_code.study import patterns, source, prefix
from .read import ORIGIN, terminal, turn, decode
from ...dynamics import Sector


def bill(word, j):
    """Move an initial vacancy rightward by j bookings on sharp calibration copies."""
    x = ORIGIN
    work = 0.0
    for t in word[:j]:
        p, odd = terminal(x, t)
        work += decode(p, odd)
        x = turn(x, t)
    return work


def field(order, j, n):
    # Move the same j-stock left piece n links into the empty section.
    q = prefix(order[:j] + (0,) * n + order[j:])
    assert q[-1] == 0
    return sum(f * f for f in q)


def compare(p, space):
    trials = patterns(p)
    out = []
    for j in (3, 6, 9):
        counts = Counter()
        work = 0.0
        for a, wt in trials.items():
            w = a + (4 + p,)
            f = prefix(w)[j]
            counts[f] += wt**2
            d = bill(w, j)
            work += wt**2 * d / 162
            for n in (1, 8, space):
                cost = field(w, j, n) - field(w, j, 0)
                assert cost == n * f * f and abs(cost / 108 - n * d) < 2e-10
        out.append(
            dict(
                cut=j,
                flux_weight=sorted([int(f), v] for f, v in counts.items()),
                inferred_per_link=work,
                total_at_limit=space * work,
            )
        )
    return out


def reassignment():
    # Six colours, two uppers and two lowers. Do not restrict the intervening exchanges.
    w = (4, 1, 1, 1, 5, 1, 4, 1, 1, 5)
    reachable = []
    for j in range(1, 10):
        possible = set()
        for ids in combinations(range(10), j):
            group = tuple(w[i] for i in ids)
            possible.add(prefix(group)[-1])
        reachable.append(min(i * i for i in possible))
    # Put the sixth and seventh ranks on 16-12. Keep all other stocks fixed.
    s = Sector(((16, 12),), {16: w[5], 12: w[6]}, (prefix(w)[6],))
    assert s.fluxes == ((1,), (0,))
    moved = w[:5] + (w[6], w[5]) + w[7:]
    assert prefix(moved)[6] == 0
    return dict(
        min_square=reachable,
        opened=list(w),
        changed=list(moved),
        free_probability=float(abs(s.evolve(1)[1]) ** 2),
        change_in_square=[field(v, 6, 1) - field(v, 6, 0) for v in (w, moved)],
    )


def read(mounted=False):
    route, leg = path(mounted)
    chart, _ = source(mounted)
    seats = route + [leg]
    probes = []
    for j in (1, 2, 3):
        w = (1, 1, 1, 5)
        probes.append([j, bill(w, j), field(w, j, 8) - field(w, j, 0)])
    return dict(
        manifest_sha256=chart["manifest_sha256"],
        path_endpoints=[seats[0], seats[-1]],
        empty=len(seats) - 10,
        N=compare(0, len(seats) - 10),
        P=compare(1, len(seats) - 10),
        quartet=probes,
        repartition=reassignment(),
    )


if __name__ == "__main__":
    cli(read, __file__)
