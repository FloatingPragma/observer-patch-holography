"""Separate changes under matched noise from what one set of observers can read."""

from hashlib import sha256
import json
from math import comb

from ..janus import law as janus, network
from . import audit, law, oblique, release
from .audit import check


def walk(books, source, *, second):
    """Use one sign column only. The other column would reveal the old answers."""
    h = source
    path = [h]
    axes = [books[h][0].reply.page.q]
    for r in range(len(books[h]) - 2):
        j, p = books[h][r].reply
        k, b = books[j][r].reply
        if k == h and janus.aligned(p.q, b.q):
            if second:
                exchange = network.pole(p.q, p.y) == network.pole(b.q, b.y)
            else:
                exchange = p.x != b.x
            if exchange:
                h = j
        path.append(h)
        axes.append(books[h][r + 1].reply.page.q)
    return path, axes


def pair(seed, sha):
    def request(h, t):
        return None if t else 0

    a = [0] * 80
    b = [network.opp[0], *a[1:]]
    left = law.settle(1, seed, a, request, order=2)
    right = law.settle(1, seed, b, request, order=1)
    path, axes = walk(left, 0, second=True)
    visible, questions = walk(left, 0, second=False)
    for r, where in enumerate(path):
        for h in range(80):
            j, p = left[h][r].reply
            k, q = right[h][r].reply
            check((j, p.q, p.y) == (k, q.q, q.y))
            factor = -1 if where == h else 1
            check((p.x, p.w) == (factor * q.x, factor * q.w))
    for initial, books in ((a, left), (b, right)):
        check(audit.independent(1, seed, initial, request, books) == 11)
        sha.update(bytes.fromhex(audit.digest(books)))
    return dict(second=path, axes=axes, first=visible, requests=questions)


def inference(hits, trials, ratios):
    """Two equal-tail tests per column with family error at most 5 per cent."""

    def binomial(p, q, k):
        return comb(trials, k) * p**k * (q - p) ** (trials - k)

    feasible = []
    best = None
    for t, (p, q) in enumerate(ratios, 1):
        mass = [binomial(p, q, k) for k in range(trials + 1)]
        total = q**trials
        check(sum(mass) == total)
        if min(sum(mass[: hits + 1]), sum(mass[hits:])) * 40 * len(ratios) > total:
            feasible.append(t)
        if best is None or mass[hits] * best[1] > best[0] * total:
            best = mass[hits], total, t
    return dict(hits=hits, estimate=best[2], compatible=feasible)


def clock():
    near = network.levels()[0][0].across.tolist()
    ratios = [(oblique.transport(near, 0, t)[0], 18**t) for t in range(1, 6)]
    sha = sha256()
    samples = []
    start = 14184100
    for i in range(256):
        books, end = release.launch(0, start + i, [0], 0, order=i % 3)
        check(end == 5)
        samples.append([int(entry.reply.page.w < 0) for entry in books[0][1:-1]])
        sha.update(bytes.fromhex(audit.digest(books)))
    # Each invocation receives just one unordered count and the calibration.
    results = [
        inference(sum(column), len(samples), ratios)
        for column in zip(*samples, strict=True)
    ]
    return dict(
        seed=start,
        count=len(samples),
        rates=[list(r) for r in ratios],
        sha256=sha.hexdigest(),
        results=results,
    )


def survey():
    sha = sha256()
    start = 14184000
    pairs = [pair(start + i, sha) for i in range(32)]
    return dict(
        atlases=[network.levels()[i][1].mesh[0]["native_sha256"] for i in (0, 1)],
        seed=start,
        sha256=sha.hexdigest(),
        pairs=pairs,
        clock=clock(),
    )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
