"""Forecast a solitary mobile excess from the next paid sides in the cold books."""

from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
N = 38
DONORS = [*range(N), None]


def packed(data):
    return json.dumps(data, separators=(",", ":"), sort_keys=True).encode()


def read(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def save(name, data):
    (HERE / name).write_bytes(gzip.compress(packed(data), mtime=0))


def measured_hands(cold, near, priority):
    outgoing, incoming = Counter(), Counter()
    hands = []
    for u, seq in enumerate(cold):
        tape = bytes.fromhex(seq)
        issues = []
        for word in tape:
            d = word & 7
            if d < 3:
                if issues:
                    assert d == (issues[-1] + 1) % 3
                issues.append(d)
                outgoing[u, near[u][d], word >> 3] += 1
            else:
                assert 3 <= d < 6
                incoming[priority[u][d - 3], u, word >> 3] += 1
        assert set(issues) == {0, 1, 2} and 4 + len(tape) - 2 * len(issues) == 1
        hands.append((issues[-1] + 1) % 3)
    assert Counter({k: v for k, v in outgoing.items() if k[1] < N}) == incoming
    return hands


def walk(near, inlet, hand, site, hub):
    word = bytearray()
    while site is not None and site < N:
        d = hand[site]
        hand[site] = (d + 1) % 3
        target = near[site][d]
        if site == hub:
            word.append(d)
        if target == hub:
            word.append(inlet[site])
        site = target
    return word.hex()


def forecast(cal):
    near = cal["near"]
    panels = []
    for row in cal["openings"]:
        priority = cal["priority"][int(row["reverse"])]
        opening = measured_hands(row["books"], near, priority)
        rigs = []
        for hub in (0, 1):
            inlet = {u: 3 + i for i, u in enumerate(priority[hub]) if u >= 0}
            menu = []
            for donor in DONORS:
                hand = opening.copy()
                menu.append(
                    [
                        walk(near, inlet, hand, site, hub)
                        for site in [donor, *([hub] * 7)]
                    ]
                )
            rigs.append(menu)
        panels.append(rigs)
    return panels
