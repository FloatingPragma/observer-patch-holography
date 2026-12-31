"""What the sign of a returning pair depends on."""

from collections import Counter
from functools import cache
from pathlib import Path
from runpy import run_path


LAB = run_path(str(Path(__file__).with_name("circuit_run.py")))
ordinary, step = LAB["ordinary"], LAB["step"]
A, B = LAB["A"], LAB["B"]


def filled():
    """A second decomposition with the exact same initial hands and payments."""
    full = LAB["offsets"](4, 15, 33)
    sites = set().union(*(set(f) for f in full.values()))
    large = set()
    for t in range(-2, 33):
        assert full[t] == full[t % 4]
        for x in sites:
            if sum(x) % 3 != t % 2:
                continue
            _, n = ordinary(x, t % 4)
            count = n+full[t][x]-full[t-2][x]
            assert 0 <= count <= 3
            if count == 3:
                large.add(x)
    for mask in range(16):
        active = LAB["offsets"](4, mask, 33)
        missing = {t: full[t]-active[t] for t in full}
        for t in range(-2, 33):
            assert active[t]+missing[t] == full[t]
            assert missing[t].total() == 2*(4-mask.bit_count())
            following = Counter()
            for x in sites:
                if sum(x) % 3 != t % 2:
                    continue
                h, n = ordinary(x, t % 4)
                start = h+full[t-2][x]
                count = n+full[t][x]-full[t-2][x]
                early = missing[t-2][x]
                holes = missing[t][x]
                assert 0 <= holes <= count
                # Both the starting hand and the stock at the first service agree.
                assert start-early == h+active[t-2][x]
                assert count-holes+early == n+active[t][x]-active[t-2][x]
                for i in range(holes):
                    following[step(x, start+count-1-i)] += 1
            assert following == missing[t+1]
        if mask == 1:
            for t in range(4):
                assert not set.intersection(*(set(active[s]) for s in range(t, 16, 4)))
    # Each phase class of the orbit occupies different sites at a fixed transfer.
    # A periodic background advance dominating one lap must dominate their union.
    one = LAB["offsets"](4, 1, 33)
    for t in range(4):
        envelope = Counter()
        for u in range(t, 16, 4):
            envelope |= one[u]
        assert envelope == full[t] and envelope.total() == 8
    return sites, large


@cache
def slots(x):
    """The one-payment phase and the forced order of additional doors."""
    t = sum(x) % 3
    if ordinary(x, t)[1] == 2:
        t += 2
    h, n = ordinary(x, t)
    assert n == 1
    return t, (step(x, h+1), step(x, h), step(x, h+2))


def force(rounds=60):
    """Lower bounds on both phase advances under a second one/two reference."""
    required = {A: 3, B: 3}
    for _ in range(rounds):
        copies = [Counter() for _ in range(4)]
        for x, k in required.items():
            t, destinations = slots(x)
            for i, y in enumerate(destinations[:k]):
                copies[(t+1+2*(i == 1)) % 4][y] += 1
        updated = required.copy()
        for x in set().union(*copies):
            t, _ = slots(x)
            u, v = copies[t][x], copies[(t+2) % 4][x]
            assert u <= 2 and v <= 1
            updated[x] = max(updated.get(x, 0), 2*u-1, 2*v)
        required = updated
    return required


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    panel, exceptional = filled()
    print("sites", len(panel), "three issues", sorted(exceptional))
    bounds = force()
    print("forced", len(bounds), Counter(bounds.values()))
    assert bounds[0, 12] == bounds[-2, 12] == 3
    assert bounds[-12, 0] == bounds[-14, 0] == 3
