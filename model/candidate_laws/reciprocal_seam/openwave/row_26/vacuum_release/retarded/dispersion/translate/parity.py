"""Resolve the relative phase of two whole placements by local charge counts."""

import argparse
from collections import defaultdict
import json
from pathlib import Path

from .paths import CHARGE_THIRDS, forward, k, key, shield, swap_term, visibility, curls


def pairings():
    left = shield()
    right = {(a, b + 3): z for (a, b), z in left.items()}
    waiting = defaultdict(list)
    out = []
    for point in sorted(left.keys() | right.keys(), key=key):
        i = key(point)[0]
        a = left.get(point, k.UPPER)
        b = right.get(point, k.UPPER)
        assert CHARGE_THIRDS[a] != CHARGE_THIRDS[b]
        if waiting[i, b, a]:
            path = [waiting[i, b, a].pop(0)]
            while key(path[-1])[1] < key(point)[1]:
                path.append(forward(path[-1]))
            assert path[-1] == point
            out.append(path)
        else:
            waiting[i, a, b].append(point)
    assert not any(waiting.values())
    return left, right, out


def trial(initial, actions):
    """Routed permutations for the specified choices of half-swap terms."""
    words = dict(initial)
    flow = defaultdict(int)

    def exchange(x, y):
        swap = swap_term(words.get(x, k.UPPER), words.get(y, k.UPPER), flow[x, y])
        words[x], words[y] = swap.left, swap.right
        flow[x, y] = swap.flux

    for path, choice in actions:
        edges = list(zip(path[:-1], path[1:], strict=True))
        for e in edges[:-1]:
            exchange(*e)
        if choice:
            exchange(*edges[-1])
        for e in reversed(edges[:-1]):
            exchange(*e)
    return {x: w for x, w in words.items() if w != k.UPPER}, {
        e: w for e, w in flow.items() if w
    }


def read():
    left, right, routes = pairings()
    n = len(routes)
    final, current = trial(left, [(path, 1) for path in routes])
    assert final == right
    endpoints = [p for path in routes for p in (path[0], path[-1])]
    assert len(set(endpoints)) == 2 * n == 30
    hist = [[0] * (n + 1) for _ in range(4)]
    for mask in range(1 << n):
        m = mask.bit_count()
        a, b = 1j**m, 1j ** (n - m)
        for counts, phase in zip(hist[:3], (1, 1j, -1j), strict=True):
            counts[m] += int(abs(a + phase * b) ** 2)
        hist[3][m] += 2
    denom = 2 << n

    def parity(counts):
        assert sum(counts) == denom
        return sum((-1) ** m * w for m, w in enumerate(counts)) / denom

    return dict(
        pairs=[[key(p[0])[0], key(p[0])[1], key(p[-1])[1]] for p in routes],
        full_exchanges=2 * sum(len(p) - 2 for p in routes),
        half_exchanges=n,
        outcomes=2**n,
        matched_histogram_pi_over_two=hist[1],
        denominator=denom,
        matched_parity=[parity(counts) for counts in hist],
        blank_parity_pi_over_two=round(visibility(384, curls(current)), 11),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    data = read()
    if p.parse_args().verify:
        assert data == json.loads(Path(__file__).with_name("readings.json").read_text())
        print("Verified all 32768 charge reports, phase reversal and pooled control.")
    else:
        print(json.dumps(data, indent=2, allow_nan=False))
