"""Held-out comparison of endpoint rank differences and elapsed payments."""

from fractions import Fraction
import json
from math import sqrt
from pathlib import Path
import sys

from . import account, release
from .. import candidate, readings

FILE = Path(__file__).with_suffix(".json")
FIRST = 202612229000
N = 512
STOPS = (12, 32, 128)


def audit(peers, path):
    ranks = [0] * len(peers)
    active = release.SOURCE
    total = 0
    snapshots = []
    for t, (i, j, k, *_) in enumerate(path, 1):
        assert i == active and k == ranks[i] and j in peers[i]
        total += 12 * ranks[j] - sum(ranks[w] for w in peers[i])
        ranks[i] += 1
        active = j
        if t in STOPS or t == len(path):
            cost = account.endpoint(peers, ranks)
            assert cost - 6 * t + 12 * ranks[active] == total
            snapshots.append(total)
    assert active == release.TARGET and ranks[active] == 0
    while len(snapshots) < len(STOPS) + 1:
        snapshots.append(total)
    return dict(steps=t, cost=cost, stopped=snapshots[:3], terminal=total)


def check():
    board = release.federation(0)
    peers = candidate.contacts(board)
    model = account.ideal(peers, release.SOURCE, release.TARGET)
    variance = Fraction(model["variance"])
    opening = release.opening(board, False)
    rows = []
    for seed in range(FIRST, FIRST + N):
        pages = candidate.settle(board, opening, seed=seed)
        _, path = release.path_and_clocks(board, pages, False)
        rows.append(
            dict(seed=seed, digest=readings.digest(pages), **audit(peers, path))
        )
    steps = sum(r["steps"] for r in rows)
    cost = sum(r["cost"] for r in rows)
    error = sum(r["terminal"] for r in rows)
    assert error == cost - 6 * steps
    return dict(
        model=model,
        arms=N,
        steps=steps,
        cost=cost,
        residual=error,
        mean=error / N,
        units=round(error / sqrt(N * variance), 8),
        stopped={
            str(t): sum(r["stopped"][k] for r in rows) for k, t in enumerate(STOPS)
        },
        rows=rows,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    result = check()
    if sys.argv[1:] == ["--write"]:
        with FILE.open("x") as f:
            f.write(json.dumps(result, indent=1) + "\n")
    assert result == json.loads(FILE.read_text())
    print({k: v for k, v in result.items() if k != "rows"})
