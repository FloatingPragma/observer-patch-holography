"""Decode science and survey grants from the uninterrupted book of observer 0."""

from collections import Counter
from functools import lru_cache
from gzip import decompress
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
DIGEST = "82c3bfb7f8562fc40d455aae164541a4c5d483436168291b7a06ae3725b8412f"
SITES = (0, 7, 33, 65)
DOOR = ((2, 1, 3), (-1, -1, 0), (-1, -1, 0), (0, -1, -1))
WARM = (1, 1, 2, 2, 3, 3)
Q = tuple(i for i in range(4) for _ in range(18))
ZERO = (0, 0, 0, 0)


@lru_cache(None)
def pay(s, i):
    """One grant through clearance, using indices in SITES."""
    out = [bytearray() for _ in SITES]
    hand = list(s)
    while True:
        k = hand[i]
        out[i].append(k)
        hand[i] = (k + 1) % 3
        j = DOOR[i][k]
        if j == -1:
            return tuple(hand), tuple(map(bytes, out)), (SITES[i], k)
        out[j].append(3 if j else 6 - i)
        i = j


def book(wallet):
    s = ZERO
    raw = [bytearray() for _ in SITES]
    cuts, funding = [], []
    for i in wallet:
        funding.append([SITES[i], len(raw[i]), 1])
        s, tapes, _ = pay(s, i)
        for w, x in zip(raw, tapes, strict=True):
            w.extend(x)
        cuts.append(list(map(len, raw)))
    return dict(
        cuts=cuts,
        funding=sorted(funding),
        collector=len(wallet),
        books=[x.hex() for x in raw],
    )


def survey(s):
    start = s
    w = b""
    for i in Q:
        s, v, _ = pay(s, i)
        w += v[0]
    assert s == start and len(w) == 90
    return w


def sign(w):
    return bytes(v >= 3 for v in w)


def lcp(w, v):
    return next(
        (i for i, (a, b) in enumerate(zip(w, v)) if a != b), min(len(w), len(v))
    )


def certify():
    states = []
    for s in product(range(3), repeat=4):
        j = DOOR[0][s[0] - 1]
        if DOOR[j][s[j] - 1] != 0:
            states.append(s)
    assert len(states) == 54
    probe = {s: survey(s) for s in states}
    forward, backward, rev, prices = {}, {}, {}, Counter()
    for s in states:
        assert rev.setdefault(probe[s][-28:], s) == s
        for i in range(4):
            u, w, e = pay(s, i)
            full = w[0] + probe[u]
            assert forward.setdefault((s, sign(full[:8])), i) == i
            key = (u, (probe[s] + w[0])[-18:])
            assert backward.setdefault(key, (s, i)) == (s, i)
            for j in SITES[1:]:
                if j != e[0]:
                    prices[e, j, (u[0] - 1) % 3, (u[SITES.index(j)] - 1) % 3] += 1
    assert len(forward) == len(backward) == 216 and len(rev) == 54
    assert len({w[:8] for w in probe.values()}) == 54
    assert max(lcp(a[::-1], b[::-1]) for a, b in combinations(probe.values(), 2)) == 27
    assert (
        max(
            lcp(a[::-1], b[::-1])
            for (s, a), (u, b) in combinations(backward, 2)
            if s == u
        )
        == 17
    )

    pairs = []
    for s in states:
        entries = []
        for i in range(4):
            u, w, _ = pay(s, i)
            entries.append(w[0] + probe[u])
        pairs.extend(combinations(entries, 2))
    assert max(lcp(a, b) for a, b in pairs) == 7
    for signs, chosen in ((False, (2, 4, 6, 8)), (True, (1, 3, 5, 6, 37))):
        masks = []
        for j in range(90):
            mask = 0
            for a, b in pairs:
                mask = (mask << 1) | (
                    (a[j] >= 3) != (b[j] >= 3) if signs else a[j] != b[j]
                )
            masks.append(mask)
        goal = (1 << len(pairs)) - 1

        def covers(indices):
            seen = 0
            for j in indices:
                seen |= masks[j - 1]
            return seen == goal

        assert covers(chosen)
        # If two slots eliminate the same candidate pairs, either can replace the other.
        distinct = {v: j + 1 for j, v in enumerate(masks)}
        assert not any(
            covers(c) for c in combinations(distinct.values(), len(chosen) - 1)
        )
    s = (0, 0, 1, 0)
    for i, eighth, end, n in ((0, 2, (33, 1), 7), (1, 5, (7, 0), 3)):
        u, w, e = pay(s, i)
        assert (w[0] + probe[u])[:8] == bytes((0, 1, 2, 3, 0, 4, 1, eighth))
        assert e == end and prices[e, 65, (u[0] - 1) % 3, (u[3] - 1) % 3] == n
    assert len({pay(ZERO, i)[0] for i in range(4)}) == 4
    return forward, backward, rev, prices


def decode(raw, forward, backward, rev):
    warm = bytes.fromhex(book(WARM)["books"][0])
    assert len(warm) == 6
    signs = sign(raw)
    # The forward run only reads the signs, knowing the calibrated warm-up.
    s = ZERO
    pos = len(warm)
    out = []
    while pos < len(raw):
        i = forward[s, signs[pos : pos + 8]]
        u, w, e = pay(s, i)
        out.append((s, i, u, e))
        s = u
        pos += 90 + len(w[0])
    assert pos == len(raw)

    # Independent backward parse. The number of science purchases is not an input.
    u = rev[raw[-28:]]
    end = len(raw)
    reverse = []
    while end > len(warm):
        start = end - 90
        if start >= len(warm) + 90:
            s, i = backward[u, raw[start - 18 : start]]
        else:
            s = ZERO
            (i,) = [i for i in range(4) if pay(s, i)[0] == u]
        z, w, e = pay(s, i)
        assert z == u
        reverse.append((s, i, u, e))
        end = start - len(w[0])
        u = s
    assert end == len(warm) and out == reverse[::-1]
    return out


def main():
    raw = decompress((HERE / "triangle.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    ordinary, measured = json.loads(raw)
    f, b, r, prices = certify()
    events = decode(bytes.fromhex(measured["books"][0]), f, b, r)
    # Predict both banks and all reference weights before disclosing the hidden books.
    wallet = tuple(i for _, i, _, _ in events)
    plain = book(WARM + wallet)
    probe = book(WARM + tuple(k for i in wallet for k in (i, *Q)))
    expected = []
    for _, _, u, e in events:
        for j in SITES[1:]:
            if j != e[0]:
                expected.append(
                    ((e, j), prices[e, j, (u[0] - 1) % 3, (u[SITES.index(j)] - 1) % 3])
                )
    assert plain == ordinary and probe == measured
    T = run_path(str(HERE / "triangle.py"))
    actual = T["observed"](ordinary, measured)
    assert expected == [(cut, w) for cut, v, w in actual]
    assert all(T["price"](v) == w for cut, v, w in actual)
    assert len(events) == 216 and len(actual) == 432
    print(
        "216 buyers and opening pairs both ways. All cuts, records and 432 prices agree."
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Run with assertions enabled and no arguments.")
    main()
