"""What amount can a local account conserve on Folio's one-unit release?"""

from collections import Counter, deque
from fractions import Fraction
import gzip
import json
from math import fsum, isclose, log, log1p, sqrt
from statistics import stdev

from flint import fmpq_mat

from . import control, release
from .. import candidate, readings
from model.executable_model.carrier import federation


def reachable(adjacent, live, source):
    seen = {source}
    queue = deque([source])
    while queue:
        i = queue.popleft()
        for j in (adjacent[i] & live) - seen:
            seen.add(j)
            queue.append(j)
    return seen


def hubs(adjacent, live, source, i, z):
    """Choose the hub and two alternatives for equal-length excursions."""
    common = adjacent[i] & adjacent[z] & live
    if source not in (i, z):
        common &= reachable(adjacent, live - {i, z}, source)
    # If the source is an endpoint, one payment takes it to any common hub.
    for j in common:
        left = (adjacent[j] & live) - adjacent[z] - {z}
        right = (adjacent[j] & live) - adjacent[i] - {i}
        for u in left:
            for v in right - adjacent[u] - {u}:
                yield j, u, v


def structure(peers, source, sink):
    """Check the graph hypotheses for all ranks in ACCOUNT.md."""
    live = set(range(len(peers))) - {sink}
    adjacent = [set(row) for row in peers]
    assert source in live and adjacent[sink]
    for i, row in enumerate(adjacent):
        assert i not in row and all(i in adjacent[j] for j in row)
    assert reachable(adjacent, live, source) == live
    # At i compare paying j directly to paying j after i -> w -> i.
    # For neighbouring i,z compare i -> j to i -> z -> j.
    degree = min(len(adjacent[i] & live) for i in live)
    assert degree >= 2
    shared = []
    choices = []
    for i in live:
        for z in adjacent[i] & live:
            if i >= z:
                continue
            shared.append(len(adjacent[i] & adjacent[z] & live))
            choices.append(sum(1 for _ in hubs(adjacent, live, source, i, z)))
    assert min(shared) >= 1
    assert min(choices) >= 1
    return dict(
        holders=len(live),
        edges=len(shared),
        minimum_choices=degree,
        minimum_common=min(shared),
        minimum_hub_triples=min(choices),
        sink_edges=len(adjacent[sink]),
    )


def residual(value, k, prior, ell):
    """Receiver gain less sender loss, from two records of a unit payment."""
    return value(prior + 1, ell) - value(prior, ell) + value(0, k + 1) - value(1, k)


def rectangle(peers, path, where):
    """One archived prefix and three possible paths to the same current holder."""
    left, right = {44, 105}, {31, 7}
    assert [(i, j) for i in left for j in right if j in peers[i]] == [(44, 31)]
    prefix = [row[0] for row in path[:where]]
    ranks = {}
    for x in (0, 1):
        for y in (0, 1):
            route = prefix + [44, 105] * x + [44] + [31, 7] * y + [31, 55]
            assert route[0] == release.SOURCE and release.TARGET not in route
            assert all(j in peers[i] for i, j in zip(route, route[1:]))
            if (x, y) == (1, 0):
                assert route == [row[0] for row in path[: len(route)]]
            ranks[x, y] = Counter(route[:-1])
    for (x, y), count in ranks.items():
        assert count == ranks[0, 0] + Counter({44: x, 105: x, 31: y, 7: y})
        assert (count[44], count[31]) == (1 + x, 1 + y)
    # Both levels move from (B+1)/B to (B+2)/B. Compare the isolated
    # mixed differences to sums on all undirected contacts at each cut.
    step = log1p(1 / (candidate.B + 1))
    lo = 1 + 1 / candidate.B
    hi = 1 + 2 / candidate.B
    predicted = dict(
        directed=-step / candidate.B,
        half_squared=-(step**2),
        root=-4 * (sqrt(hi) - sqrt(lo)) ** 2,
        symmetric=-step / candidate.B,
    )

    def at_cut(rank):
        levels = [1 + rank[i] / candidate.B for i in range(len(peers))]
        pairs = [
            (levels[i], levels[j]) for i, row in enumerate(peers) for j in row if i < j
        ]
        assert len(pairs) == 1440
        return dict(
            directed=fsum(a * log(a / b) - a + b for a, b in pairs),
            half_squared=fsum((log(a) - log(b)) ** 2 / 2 for a, b in pairs),
            root=fsum(2 * (sqrt(a) - sqrt(b)) ** 2 for a, b in pairs),
            symmetric=fsum((a - b) * (log(a) - log(b)) / 2 for a, b in pairs),
        )

    totals = {key: at_cut(rank) for key, rank in ranks.items()}
    for name, value in predicted.items():
        mixed = fsum((-1) ** (x + y) * t[name] for (x, y), t in totals.items())
        assert isclose(mixed, value, abs_tol=1e-14, rel_tol=0)
    return dict(
        ranks=[[r[44], r[31]] for r in ranks.values()],
        totals=list(totals.values()),
        **predicted,
    )


def example(board, pages):
    """Read the opposite-sign arm, preserving every refusal and final absorption."""
    _, path = release.path_and_clocks(board, pages, False)
    ranks = Counter()
    ranked = []
    for i, j, k, _, _, _w, _ in path:
        assert ranks[i] == k
        prior = -int(j == release.TARGET)
        assert residual(lambda b, n: b, k, prior, ranks[j]) == 0
        # Compare b times the local level in 1/B units.
        mismatch = residual(lambda b, n: b * (candidate.B + n), k, prior, ranks[j])
        assert mismatch == ranks[j] - k
        ranked.append(mismatch)
        ranks[i] += 1
    # Revisit 44, then pay 31 for its first visit. Both versions at each
    # transfer were matched by path_and_clocks before reading the costs.
    where = next(t for t, row in enumerate(path) if row[0] == 44)
    visits = path[where : where + 4]
    assert [row[0] for row in visits] == [44, 105, 44, 31]
    assert [row[2] for row in visits] == [0, 0, 1, 0]
    assert ranked[where : where + 3] == [0, 1, -1]
    return dict(
        payments=len(path),
        attempts=sum(row[5] for row in path),
        rank_mismatches=sum(x != 0 for x in ranked),
        first_payment=where + 1,
        visits=[list(row[:6]) for row in visits],
        rectangle=rectangle(candidate.contacts(board), path, where),
    )


def endpoint(peers, ranks):
    """Half the sum of squared payment-count differences on contacts."""
    if not isinstance(ranks, Counter):
        assert len(peers) == len(ranks)
    twice = sum(
        (int(ranks[i]) - int(ranks[j])) ** 2
        for i, row in enumerate(peers)
        for j in row
        if i < j
    )
    assert twice % 2 == 0
    return twice // 2


def ideal(peers, source, sink):
    """Exact first moment of the hitting time and second moment of S-6t."""
    degree = len(peers[source])
    size = len(peers)
    a = fmpq_mat(size, size)
    for i, row in enumerate(peers):
        assert len(row) == degree and i not in row
        a[i, i] = degree
        if i != sink:
            for j in row:
                a[i, j] = -1
    g = degree * a.inv()
    for i in range(size):
        g[i, sink] = g[sink, i] = 0

    def product(i, w, v):
        # Count both orders of two visits before i, merging equal times once.
        return (
            g[source, w] * g[w, v] * g[v, i]
            + g[source, v] * g[v, w] * g[w, i]
            - int(w == v) * g[source, w] * g[w, i]
        )

    variance = sum(
        (degree * int(w == v) - 1) * product(i, w, v)
        for i, row in enumerate(peers)
        for w in row
        for v in row
    )
    return dict(
        mean_steps=str(sum(g[source, w] for w in range(size))), variance=str(variance)
    )


def stopped(board, peers, row):
    """Read the terminal score twice, from matched increments and final counts."""
    pages = candidate.settle(board, release.opening(board, False), seed=row["seed"])
    assert readings.digest(pages) == row["opposite"]
    _, path = release.path_and_clocks(board, pages, False)
    assert len(path) == row["lifetime"]
    ranks = [0] * len(peers)
    score = 0
    for i, j, k, *_ in path:
        assert ranks[i] == k and len(peers[i]) == 12 and j in peers[i]
        neighbours = sum(ranks[w] for w in peers[i])
        score += 12 * ranks[j] - neighbours
        ranks[i] += 1
    assert ranks[release.TARGET] == 0
    direct = endpoint(peers, ranks)
    assert score == direct - 6 * len(path)
    return score


def comparison(board, rows):
    peers = candidate.contacts(board)
    theory = ideal(peers, release.SOURCE, release.TARGET)
    assert [r["seed"] for r in rows] == list(
        range(release.SEED, release.SEED + release.N)
    )
    scores = [stopped(board, peers, r) for r in rows]
    count = len(scores)
    steps = sum(r["lifetime"] for r in rows)
    return dict(
        theory=theory,
        sample=count,
        payments=steps,
        total=6 * steps + sum(scores),
        mean=sum(scores) / count,
        observed_se=stdev(scores) / sqrt(count),
        model_se=sqrt(Fraction(theory["variance"]) / count),
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    board = federation(0)
    graph = structure(candidate.contacts(board), release.SOURCE, release.TARGET)
    pages = json.loads(gzip.decompress(control.EXAMPLE.read_bytes()))[0]
    seed = json.loads(control.FILE.read_text())["hit"]
    rows = json.loads(release.FILE.read_text())["rows"]
    assert readings.digest(pages) == next(
        r["opposite"] for r in rows if r["seed"] == seed
    )
    return dict(
        structure=graph,
        seed=seed,
        example=example(board, pages),
        stopped=comparison(board, rows),
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
