"""Run complete native Janus Pair releases and controls."""

from collections import Counter
from hashlib import sha256
import json

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import audit, law, reader


def run(level, seed, places, sha, *, enabled=True, skew=False, split=0):
    start = law.opening(level, seed, places, skew=skew)
    books = law.settle(level, seed, start, order=seed % 3, enabled=enabled, split=split)
    measured = reader.evaluate(
        level, books, places[0] if places else 0, enabled=enabled
    )
    path, _, negative, errors, _ = measured
    if not skew:
        check(negative[0] == sorted(places))
        if not split and len(places) == 1:
            check([[h] for h in path] == negative)
    if not split:
        check(errors == 0)
        check(all(len(x) == len(negative[0]) for x in negative))
    audit.independent(level, seed, start, books, enabled=enabled, split=split)
    sha.update(bytes.fromhex(digest(books)))
    return measured


def releases(level, base, number, source):
    sha = sha256()
    _, dist, end = audit.shells(level)
    paths = []
    moves = beyond = still = returns = 0
    for seed in range(base, base + number):
        path, _, _, _, _ = run(level, seed, (source,), sha)
        paths.append(path)
        jumps = sum(i != j for i, j in zip(path, path[1:]))
        moves += jumps
        still += jumps == 0
        returns += path[2] == source
        beyond += max(dist[source][i] for i in path) >= 2
    return dict(
        level=level,
        seed=base,
        source=source,
        count=number,
        end=end,
        sha256=sha.hexdigest(),
        moves=moves,
        still=still,
        returns=returns,
        beyond_one=beyond,
        traces=paths,
    )


def controls(level):
    near, _, end = audit.shells(level)
    sha = sha256()
    tally = Counter()
    for seed in range(14185000, 14185016):
        run(level, seed, (), sha)
        _, _, _, _, hits = run(level, seed, (0, near[0][0]), sha)
        tally["encounters"] += hits
        _, _, frozen, _, _ = run(level, seed, (0,), sha, enabled=False)
        check(frozen == [[0]] * (end + 1))
        _, _, skew, _, _ = run(level, seed, (), sha, skew=True)
        tally["skew_negative"] += len(skew[0])
    return dict(level=level, seed=14185000, count=16, sha256=sha.hexdigest(), **tally)


def survey():
    return dict(
        atlases=[
            network.levels()[level][1].mesh[0]["native_sha256"] for level in (0, 1)
        ],
        releases=[
            releases(level, *params)
            for level in (0, 1)
            for params in ((14185000, 64, 0), (14185100, 16, 7))
        ],
        controls=[controls(level) for level in (0, 1)],
    )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
