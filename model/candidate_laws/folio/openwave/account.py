"""What amount can a local account conserve on Folio's one-unit release?"""

from collections import Counter, deque
import gzip
import json

from . import control, release
from .. import candidate, readings
from model.executable_model.carrier import federation


def structure(peers, source, sink):
    """Check the graph hypotheses for all ranks in ACCOUNT.md."""
    live = set(range(len(peers))) - {sink}
    adjacent = [set(row) for row in peers]
    assert source in live and adjacent[sink]
    for i, row in enumerate(adjacent):
        assert i not in row and all(i in adjacent[j] for j in row)
    seen = {source}
    queue = deque([source])
    while queue:
        i = queue.popleft()
        for j in (adjacent[i] & live) - seen:
            seen.add(j)
            queue.append(j)
    assert seen == live
    # At i compare paying j directly to paying j after i -> w -> i.
    # For neighbouring i,z compare i -> j to i -> z -> j.
    degree = min(len(adjacent[i] & live) for i in live)
    assert degree >= 2
    shared = [
        len(adjacent[i] & adjacent[z] & live)
        for i in live
        for z in adjacent[i] & live
        if i < z
    ]
    assert min(shared) >= 1
    return dict(
        holders=len(live),
        edges=len(shared),
        minimum_choices=degree,
        minimum_common=min(shared),
        sink_edges=len(adjacent[sink]),
    )


def residual(value, k, prior, ell):
    """Receiver gain less sender loss, from two records of a unit payment."""
    return value(prior + 1, ell) - value(prior, ell) + value(0, k + 1) - value(1, k)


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
    return dict(structure=graph, seed=seed, example=example(board, pages))


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
