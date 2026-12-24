"""Hinge Turn settlement and a reversible comparison of incoming and retained differences."""

from hashlib import sha256
import json

import numpy as np

from ..hinge import law


def reply(x, w, r):
    """External and retained triples, with a factor six for exact integer delivery."""
    mean = 4 * sum(x)
    a, b, c = (v - u for v, u in zip(x, w, strict=True))
    turns = ((0, 0, 0), (a - b, b - c, c - a), (a - c, b - a, c - b))
    d, e, f = turns[r]
    return (
        (mean - 6 * x[0] + 3 * d, mean - 6 * x[1] + 3 * e, mean - 6 * x[2] + 3 * f),
        (6 * w[0] + 3 * d, 6 * w[1] + 3 * e, 6 * w[2] + 3 * f),
    )


def sent(wiring, x, w, counts):
    to, signs = wiring
    incoming = [0] * len(x)
    for h, q in enumerate(counts):
        i = 3 * h
        y, w[h] = reply(x[i : i + 3], w[h], q - 3)
        for k, value in enumerate(y, i):
            incoming[to[k]] = signs[k] * value
    return incoming


def verify(s, opening):
    """Independent array replay. Rotate the disagreement and recover both parts."""
    signs, _, counts = law.settle(s, opening)
    x = law.start(s, counts.astype(object))
    w = np.zeros_like(x)
    lanes = (np.arange(3)[None, :] + counts[:, None]) % 3
    while True:
        total = x.sum(axis=1, keepdims=True)
        a = 3 * x - total
        b = 3 * w
        delta = np.take_along_axis(a - b, lanes, axis=1)
        w = a + b - delta
        outgoing = signs * (2 * total - (a + b + delta))
        x = np.empty_like(x)
        x[s.across, s.back] = outgoing
        yield x


def arrivals(s, opening, length, digest):
    """The local execution generates all records. The verifier only checks them."""
    signs, _, q = law.settle_one_by_one(s, opening)
    counts = q.tolist()
    wiring = law.wiring(s, signs)
    x = law.start(s, q).ravel().tolist()
    w = [(0, 0, 0)] * s.n_homes
    check = verify(s, opening)
    for _ in range(length):
        x = sent(wiring, x, w, counts)
        row = np.array(x, dtype=object).reshape(-1, 3)
        if not np.array_equal(next(check), row):
            raise AssertionError("Independent replay differs")
        digest.update(json.dumps(x, separators=(",", ":")).encode())
        yield row


def local():
    from ..hinge.screen import Screen

    s = Screen(0)
    digest = sha256()
    data = np.array(list(arrivals(s, law.opening(s, 14130238), 15, digest)))
    scores = dict(correct=0, bypass=0, reverse=0, erase=0)
    for h in range(s.n_homes):
        reports = data[:, s.across[h], s.back[h]]
        signs = np.sign(reports[0])
        magnitudes = set(abs(reports[0]))
        if len(magnitudes) != 1:
            raise ValueError("Inconsistent opening reports")
        q, rem = divmod(magnitudes.pop(), 6)
        assert not rem and q in (3, 4, 5)
        for key in scores:
            r = 0 if key == "bypass" else (-q) % 3 if key == "reverse" else q - 3
            w = (0, 0, 0)
            for x, actual in zip(data[:-1, h], reports[1:], strict=True):
                if key == "erase":
                    w = (0, 0, 0)
                y, memory = reply(x, w, r)
                assert sum(memory) == 0
                assert sum(v * v for v in y + memory) == 36 * sum(
                    v * v for v in tuple(x) + w
                )
                scores[key] += int(np.array_equal(signs * y, actual))
                w = memory
    return dict(seed=14130238, sha256=digest.hexdigest(), scores=scores)


if __name__ == "__main__":
    print(json.dumps(local(), indent=2))
