"""An instrument that separates preparations with the same single-page law."""

from collections import Counter
from hashlib import sha256
import json
from random import Random

from ..janus import law as janus, network
from ..janus_exchange.audit import check, digest
from . import audit, law, reader

Q, A, B, C = 0, 1, 10, 11


def prepare(u, ring):
    if ring:
        if janus.aligned(Q, u) or janus.aligned(A, u):
            return A
        return B if network.side(Q, u) == 1 else C
    x, y = janus.reports(A, Q, u)
    return network.pole(Q, x * y)


def opening(seed, h, ring):
    rng = Random(f"Janus mixture/{seed}/{h}")
    u, _ = janus.exact_pole(Q, iter(lambda: rng.getrandbits(64), None))
    return prepare(u, ring), A


def question(h, r):
    return Q if r == 0 else None


def key(report):
    check(report.left.q == report.right.q == Q and report.left.y == report.right.y)
    return report.left.x, report.right.x, report.left.y


def arm(seed, ring):
    sha = sha256()
    counts = Counter()
    for i in range(64):
        initial = [opening(seed + i, h, ring) for h in range(80)]
        books = law.settle(1, seed + i, initial, question, order=i % 3)
        rows = reader.panels(1, books, key, [0])[0]
        counts.update(rows)
        audit.independent(1, seed + i, initial, books, question)
        sha.update(bytes.fromhex(digest(books)))
    return dict(
        seed=seed,
        ring=ring,
        count=64,
        sha256=sha.hexdigest(),
        table=[[*k, v] for k, v in sorted(counts.items())],
        agree=sum(v for (x, t, y), v in counts.items() if x == t),
        left=sum(v for (x, t, y), v in counts.items() if x == y),
        right=sum(v for (x, t, y), v in counts.items() if t == y),
    )


def survey():
    return dict(
        atlas=network.levels()[1][1].mesh[0]["native_sha256"],
        runs=[arm(14186000, False), arm(14186100, True)],
    )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
