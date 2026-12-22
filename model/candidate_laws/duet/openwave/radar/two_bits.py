"""Matched hold counts, followed by an independent choice of bit to read at 3."""

from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from math import comb
from pathlib import Path
import sys

import numpy as np
from flint import acb_mat, arb, arb_mat, ctx

from ..calorimeter.flight import OUT
from . import conjugate_check, order_clock

ARCHIVE = Path(__file__).with_suffix(".json.gz")
DIGEST = "577f0e5c183566507357ad083b75a8ea8a47039f83f3d6858579b73fadf4d29a"
SEED = 202612220856
N = 512
FOLLOW = 32
INPUTS = [(8, 6), (3, 9), (9, 8), (9, 2)]
SETTINGS = [
    (3, 8),
    (7, 8),
    (4, 5),
    (6, 5),
    (2, 10),
    (5, 8),
    (3, 5),
    (4, 4),
    (10, 4),
    (3, 9),
    (1, 5),
    (6, 8),
    (8, 7),
    (7, 5),
    (4, 7),
    (4, 3),
    (7, 7),
    (6, 10),
    (8, 8),
    (4, 6),
    (4, 8),
]


def block(a, b):
    return "A" * a + "B" * b + "A" * (12 - a) + "B" * (12 - b)


def code(x):
    return block(*INPUTS[x]) + "AB"


def draw(i, stream, high):
    return int(np.random.default_rng([SEED, i, stream]).integers(high))


def sample(i):
    x = draw(i, 0, 4)
    rng = np.random.default_rng([SEED, i, 2])
    return order_clock.release(code(x), rng, lambda: draw(i, 1, 2), i < FOLLOW)


def write():
    with ProcessPoolExecutor(max_workers=2) as pool:
        streams = list(pool.map(sample, range(N)))
    body = json.dumps(streams, separators=(",", ":")).encode()
    if not ARCHIVE.exists():
        with ARCHIVE.open("xb") as dest:
            dest.write(gzip.compress(body, mtime=0))
    assert gzip.decompress(ARCHIVE.read_bytes()) == body
    print(sha256(body).hexdigest(), sum(map(len, streams)))


def bit(x, y):
    return (x >> (1 - y)) & 1


def audit():
    body = gzip.decompress(ARCHIVE.read_bytes())
    assert sha256(body).hexdigest() == DIGEST
    trials = json.loads(body)
    assert len(trials) == N
    by_input = np.zeros((4, 2, 2), dtype=int)
    follow = dict(trials=FOLLOW, raw=0, clock=0, slow=0)
    for i, rows in enumerate(trials):
        x, y = draw(i, 0, 4), draw(i, 1, 2)
        clock = order_clock.read_word(rows, code(x), y, i < FOLLOW)
        (strict,) = (row for row in rows if OUT[row[4]] == "strict")
        assert strict[2] == y and strict[-2] in (0, 3, 4)
        hit = int((strict[-2] == 4) == bit(x, y))
        by_input[x, y] += (hit, 1)
        if i < FOLLOW:
            follow["raw"] += hit
            follow["slow"] += clock["called"]
            follow["clock"] += int((1 - clock["called"]) == bit(x, y))
    hits = int(by_input[:, :, 0].sum())
    numerator = sum(comb(N, k) * 3**k for k in range(hits, N + 1))
    assert 100 * numerator < 4**N
    return dict(
        records=sum(map(len, trials)),
        trials=N,
        hits=hits,
        tail=numerator / 4**N,
        hits_and_counts=by_input.tolist(),
        follow=follow,
    )


def turn(word, pulses):
    u = acb_mat([[1, 0], [0, 1]])
    for letter in word:
        u = pulses[int(letter == "B"), 1] * u
    return u


def classical(p):
    """One bit fails. Shared randomness and three symbols suffice on these inputs."""
    best = max(
        sum(bit(table[x], y) == bit(x, y) for x, y in product(range(4), range(2)))
        for table in product(range(4), repeat=4)
        if len(set(table)) <= 2
    )
    assert best == 6
    maps = ("0023", "0101", "0102", "0133", "0303", "0323", "1123", "2123", "3103")
    assert all(len(set(m)) <= 3 for m in maps)
    columns = [[1] + [bit(int(z), y) for z in m for y in range(2)] for m in maps]
    # The linear system includes normalization. An interval solve certifies
    # existence and strict positivity for the exact eight tag probabilities.
    weights = arb_mat(columns).transpose().solve(arb_mat([[x] for x in [1, *p]]))
    assert all(x > arb(".027") for x in weights.entries())
    return dict(zip(maps, map(float, weights.entries()), strict=True))


def balanced(pulses):
    """Independent second word, followed by AB and setting 1."""
    rays = []
    for a, b in SETTINGS:
        word = block(a, b)
        assert word.count("A") == word.count("B") == 12
        u = turn(word, pulses)
        undo = "B" * b + "A" * a + "B" * (12 - b) + "A" * (12 - a)
        inverse = turn(undo, pulses)
        assert all(
            abs(x) < arb("1e-40")
            for x in (inverse - u.conjugate().transpose()).entries()
        )
        rays.append(u * acb_mat([[0], [1]]))
    t = [
        (1 - abs((v.conjugate().transpose() * w)[0, 0]) ** 2) / 2
        for v, w in combinations(rays, 2)
    ]
    assert len(t) == 210 and all(x > arb(".05066762") for x in t)
    eps = 1 / arb(order_clock.BOUND)
    assert order_clock.BOUND == 4096
    # Same one-sided error budget for the full-view test on face 6.
    assert (-2 * 1_300_000 * arb(".0018") ** 2).exp() < eps
    d = 6
    inclusion = ((d - 1) * eps / 2).sqrt() + (2 * eps).sqrt()
    assert inclusion < arb(".04681") < arb(".05065") < min(t) * (1 - eps)
    assert len(rays) > comb(d, d // 2)
    # Verify the first power in the infinite family independently.
    u = turn(block(6, 6), pulses)
    assert abs((u[0, 0] + u[1, 1]) / 2 + arb(3) / 5) < arb("1e-40")
    assert abs(abs(u[0, 1]) ** 2 - (5 + arb(5).sqrt()) / 8 * arb(16) / 25) < arb(
        "1e-40"
    )
    return dict(
        settings=len(rays),
        min_T=float(min(t)),
        inclusion=float(inclusion),
        symbols=d + 1,
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    with ctx.workprec(192):
        pulses = conjugate_check.pulses()
        p = []
        for x, y in product(range(4), range(2)):
            word = code(x)
            assert word.count("A") == word.count("B") == 13
            u = pulses[0, 1 - 2 * y] * pulses[1, -1] * turn(word, pulses)
            p.append(abs(u[1, 1]) ** 2)
        predicted = sum(v if bit(i // 2, i % 2) else 1 - v for i, v in enumerate(p)) / 8
        assert arb(".83861931451") < predicted < arb(".83861931452")
        return dict(
            predicted=float(predicted),
            tag4=list(map(float, p)),
            shared_three=classical(p),
            balanced=balanced(pulses),
            **audit(),
        )


if __name__ == "__main__":
    if sys.argv[1:] == ["--regenerate"]:
        write()
    print(json.dumps(verify(), indent=2))
