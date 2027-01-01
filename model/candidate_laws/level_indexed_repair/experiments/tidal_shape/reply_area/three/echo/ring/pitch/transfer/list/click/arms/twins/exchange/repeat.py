"""Insert four quiet turns before the question."""

from collections import defaultdict
from hashlib import sha256
from gzip import decompress
from pathlib import Path
from runpy import run_path
import json

P = run_path(str(Path(__file__).with_name("paired.py")))
D = P["D"]
IDS = P["IDS"]
SPONSORS = (19, 40)


def quiet(key, src):
    pr, pair, hand, first = key
    ports = dict(zip(IDS, D["P"]["NEAR"], strict=True))
    doors = dict(zip(IDS, hand, strict=True))
    extra = {v: -int(v in pair and v != src) for v in IDS}
    credit = {v: 0 for v in IDS}
    latest = {v: [0, 0] for v in IDS}
    pages = {v: bytearray() for v in IDS}
    peers = {v: [] for v in SPONSORS}
    for step in range(56):
        incoming = defaultdict(dict)
        for u in IDS:
            if (u - step - first) % 2:
                continue
            # Sponsors have sufficient funding throughout. Track net changes.
            for _ in range(3 if u in SPONSORS else min(3, extra[u])):
                t = doors[u]
                pages[u].append(t)
                v = ports[u][t]
                doors[u] = (t + 1) % 3
                extra[u] -= 1
                if v != 42:
                    assert u not in incoming[v]
                    incoming[v][u] = latest[u][:]
        for v, messages in incoming.items():
            for slot, u in enumerate(D["P"]["slots"](pr)[v]):
                if u not in messages:
                    continue
                pages[v].append(3 + slot)
                extra[v] += 1
                credit[v] += 1
                latest[v] = list(map(max, latest[v], messages[u]))
                if v in SPONSORS:
                    a = SPONSORS.index(v)
                    latest[v][a] = credit[v]
                    peers[v].append(latest[v][1 - a])
        if step == 47:
            old = (
                doors.copy(),
                extra.copy(),
                credit.copy(),
                {u: list(w) for u, w in latest.items()},
            )
    h, x, c, w = old
    for v in IDS:
        assert doors[v] == h[v]
        assert extra[v] - x[v] == (-10 if v in SPONSORS else 0)
        assert credit[v] - c[v] == (2 if v in SPONSORS else 6 if v in (8, 23) else 3)
        assert latest[v] == [j + 2 for j in w[v]]
    assert all(11 <= c[v] <= 12 and 13 <= credit[v] <= 14 for v in SPONSORS)
    return pages, peers, credit


def check():
    raw = decompress(P["OUT"].read_bytes())
    assert sha256(raw).hexdigest() == P["SHA"]
    prefix = {}
    for pr, pair, h, first, n, src, ch, log, words, marks, _ in json.loads(raw):
        if n != 16:
            continue
        key = pr, tuple(pair), tuple(h), first
        books, peers, count = quiet(key, src)
        assert all(
            bytes.fromhex(w).startswith(books[u])
            for u, w in zip(IDS, words, strict=True)
        )
        assert all(
            count[u] < threshold
            for u, (threshold, g) in P["due"](key[1], n, ch).items()
        )
        for u, reference in zip((40, 19), marks, strict=True):
            assert count[u] < 2 * n - 1 and reference[: count[u]] == peers[u]
            assert prefix.setdefault((key, u), (books[u], peers[u])) == (
                books[u],
                peers[u],
            )
    assert len(prefix) == 40
    local = run_path(str(Path(__file__).with_name("own.py")))
    raw = decompress(local["OUT"].read_bytes())
    assert sha256(raw).hexdigest() == local["SHA"]
    nrows = 0
    for pr, pair, h, first, m, src, rule, log, words, marks, _ in json.loads(raw):
        if m != 47:
            continue
        pair = tuple(pair)
        key = pr, pair, tuple(h), first
        books, peers, count = quiet(key, src)
        relay = D["outside"](pair)[1]
        door = next(x for x in books[relay] if x < 3)
        assert all(
            count[u] < threshold
            for u, (threshold, g) in local["terms"](pair, m, door, rule).items()
        )
        assert all(
            bytes.fromhex(w).startswith(books[u])
            for u, w in zip(IDS, words, strict=True)
        )
        for u, reference in zip((40, 19), marks, strict=True):
            assert reference[: count[u]] == peers[u]
        nrows += 1
    assert nrows == 48
    print(
        "Both sources and all settings repeat the service conditions after four more turns."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
