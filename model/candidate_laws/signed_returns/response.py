"""Does the local response determine the wave coefficients without a prepared clock?"""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

import numpy as np
from sympy import Matrix

from ..level_indexed_repair import Settlement, prepare
from .chart import chart, neighbors, shell
from .experiment import PATCHES, links, record
from .replay import locations, solve
from .service import run

FORM = (F(2, 9), F(2, 9), F(-2, 9), 0, 0)
SEEDS = (1477, 714919)
RECEIPT = Path(__file__).with_name("response.tsv")


def differences(adj, pos, d, radius):
    """Use comparison indices where each receiving partner has a copy."""
    q = {}
    for u, p in pos.items():
        copies = [[x for _, _, x in d[u, v]] for v in adj[u] if v != len(adj) - 1]
        assert all(len(set(row)) == 1 for row in zip(*copies))
        q[p] = min(copies, key=len)

    def second(i, j, n, a, b):
        return q[i + a, j + b][n] + q[i - a, j - b][n] - 2 * q[i, j][n]

    def mixed(i, j, n, a, b):
        plus, minus = q[i + a, j + b], q[i - a, j - b]
        return (plus[n + 1] - plus[n - 1] - minus[n + 1] + minus[n - 1]) / 4

    for p, line in sorted(q.items()):
        i, j = p
        for n in range(1, len(line) - 1):
            if n + shell(p) + 2 > radius or any(
                len(q[w]) <= n + 1 for w in neighbors(p)
            ):
                continue
            a, b = second(i, j, n, 1, 0), second(i, j, n, 0, 1)
            c = (a + b - second(i, j, n, 1, -1)) / 2
            features = (a, b, c, mixed(i, j, n, 1, 0), mixed(i, j, n, 0, 1))
            yield p, features, line[n + 1] + line[n - 1] - 2 * line[n]


def identify(rows):
    """Five readings fix all coefficients within the stated class."""
    central = [(x, y) for p, x, y in rows if p == (0, 0)]
    a = Matrix([x for x, _ in central[:5]])
    b = Matrix([y for _, y in central[:5]])
    assert a.shape == (5, 5) and a.det() != 0
    return tuple(a.inv() * b)


def failures(rows):
    return sum(
        sum(a * b for a, b in zip(FORM, x, strict=True)) != y for _, x, y in rows
    )


def admits_rate(d, adj, root, v, radius):
    """Can any constant change of the listener's credit unit keep this relation?"""
    marks = [
        max(t for _, t, _ in triple) for triple in zip(*(d[i, v] for i in adj[v]))
    ][:radius]
    assert len(marks) == radius
    line = [q for _, _, q in d[root, v]]
    ratios = set()
    for i in range(1, radius - 1):
        a, b = marks[i] - marks[i - 1], marks[i + 1] - marks[i]
        assert a > 0 and b > 0
        accel = (
            2 * ((line[i + 1] - line[i]) / b - (line[i] - line[i - 1]) / a) / (a + b)
        )
        target = line[i + 1] + line[i - 1] - 2 * line[i]
        if target:
            ratios.add(accel / target)
        elif accel:
            return False
    return not ratios or (len(ratios) == 1 and min(ratios) > 0)


def response(patch, seed, stock, reverse):
    level, root, radius = patch
    a = prepare(level, stock=stock, seed=seed, reverse_priority=reverse)
    adj = a.near.tolist()
    pos = chart(adj, root, radius)
    # Every active lane-zero register pays before it can receive. Its ready
    # door at issue is independently checked against the first paid ticket.
    opening = {u: int(a.hand[u]) - 1 for u in range(0, a.sink, 2) if a.active[u]}
    bank = Settlement(a)
    out = run(bank, opening)
    other = Settlement(a).advance(reverse=True)
    assert bank.fingerprint() == other.fingerprint() and np.array_equal(
        bank.tape, other.tape
    )
    books = {int(h): other.words(h).tobytes() for h in np.flatnonzero(a.active)}
    directions = {u: (books[u][0] & 7) - 1 for u in books if u % 2 == 0}
    assert directions == opening
    index = locations(adj, a.priority.tolist(), books)
    assert solve(adj, books, index, directions) == out
    d = links(out)
    rows = list(differences(adj, pos, d, radius))
    assert identify(rows) == FORM and not failures(rows)
    control = links(solve(adj, books, index, directions, keep=False))
    missed = failures(differences(adj, pos, control, radius))
    assert missed > 0
    passed = [v for v in adj[root] if admits_rate(d, adj, root, v, radius)]
    digest = sha256()
    record(digest, "first-door", out)
    return (
        level,
        seed,
        stock,
        int(reverse),
        len(rows),
        missed,
        ",".join(map(str, passed)) or "-",
        sha256(bank.tape).hexdigest(),
        digest.hexdigest(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the replay")
    cases = [
        (p, seed, stock, rev)
        for seed in SEEDS
        for p in PATCHES[2:]
        for stock in (4, 2)
        for rev in (False, True)
    ]
    lines = RECEIPT.read_text(encoding="utf-8").splitlines()[1:]
    for case, expected in zip(cases, lines, strict=True):
        assert "\t".join(map(str, response(*case))) == expected
        print("Verified", case, flush=True)
