"""Delay a fixed probe by four sponsor turns after two preparation payments."""

from collections import defaultdict
from hashlib import sha256
from gzip import decompress
from pathlib import Path
from runpy import run_path
import json

READ = run_path(str(Path(__file__).with_name("readout.py")))
P = READ["P"]
D = P["D"]
IDS = P["IDS"]
SPONSORS = (19, 40)


def prepared(key, src):
    pr, pair, hand, first = key
    ports = dict(zip(IDS, D["P"]["NEAR"], strict=True))
    doors = dict(zip(IDS, hand, strict=True))
    extra = {v: -int(v in pair and v != src) for v in IDS}
    credit = {v: 0 for v in IDS}
    latest = {v: [0, 0] for v in IDS}
    pages = {v: bytearray() for v in IDS}
    peers = {v: [] for v in SPONSORS}
    todo = READ["grants"](pair, 3, 0)
    slots = D["P"]["slots"](pr)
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
            for slot, u in enumerate(slots[v]):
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
        for u, t in list(todo.items()):
            if credit[u] >= t:
                extra[u] += 1
                del todo[u]
        if step == 47:
            assert not todo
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
    raw = decompress(READ["OUT"].read_bytes())
    assert sha256(raw).hexdigest() == READ["SHA"]
    matching = {}
    cases = set()
    for pr, pair, h, first, src, mask, q, _, words, marks, _ in json.loads(raw):
        if mask != 3 or q != 8:
            continue
        pair = tuple(pair)
        key = pr, pair, tuple(h), first
        pages, peers, credit = prepared(key, src)
        relay = D["outside"](pair)[2]
        assert credit[relay] in (40, 41) and credit[relay] < 6 * q - 3
        assert all(
            bytes.fromhex(w).startswith(pages[v])
            for v, w in zip(IDS, words, strict=True)
        )
        for v, reference in zip((40, 19), marks, strict=True):
            assert reference[: credit[v]] == peers[v]
            assert matching.setdefault((key, v), (pages[v], peers[v])) == (
                pages[v],
                peers[v],
            )
        cases.add((key, src))
    assert cases == {(key, src) for key in READ["OWN"]["cases"]() for src in key[1]}
    print(
        "All 16 preparations match the archive through turn 28. Four more turns delay the probe by six local receipts."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
