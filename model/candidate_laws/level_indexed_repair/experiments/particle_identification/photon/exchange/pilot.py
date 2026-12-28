"""Reproduce the four selected delayed-pair calibrations independently of native service."""

from pathlib import Path

HERE = Path(__file__).resolve().parent
from collector import collar, neighbours

J = 1676
SOURCES = (1679, 1689)
DETECTORS = (1301, 1311)
KNOBS = (1676, 1301, 1311, 1299)
WORDS = (42, 2, 15, 0)
DRAIN = 653


def contacts():
    _, _, dist = collar(DRAIN, 12)
    return {
        2 * h + s: tuple(2 * v + 1 - s for v in neighbours(h))
        for h in dist
        for s in (0, 1)
        if h % 257 != 139
    }


def hands_for(near, word):
    rng = 39
    bank = {}
    for u in range(max(near) + 1):
        rng = (48271 * rng) % 2147483647
        if u in near:
            bank[u] = rng % 3
    for k, u in enumerate(KNOBS):
        bank[u] = (word // (3**k)) % 3
    for u in SOURCES:
        bank[u] = near[u].index(J)
    return bank


def closure(near, hands, starts):
    hand = hands.copy()
    exits = []
    for start in starts:
        u = start
        while True:
            k = hand[u]
            hand[u] = (k + 1) % 3
            v = near[u][k]
            if v // 2 % 257 == 139:
                assert v // 2 == DRAIN and u in DETECTORS
                exits.append(DETECTORS.index(u))
                break
            u = v
    return exits


if __name__ == "__main__":
    near = contacts()
    for word in WORDS:
        h = hands_for(near, word)
        print(
            word,
            *[
                closure(near, h, starts)
                for starts in (SOURCES[:1], SOURCES[1:], SOURCES, SOURCES[::-1])
            ],
        )
