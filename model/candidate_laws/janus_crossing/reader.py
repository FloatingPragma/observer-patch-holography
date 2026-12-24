"""Paired launches and a reader that never receives the second channel."""

from itertools import combinations

from ..janus_carry.reader import reduce_row
from ..janus_recall.reader import predict as free


def coupling(near, x):
    """Off-diagonal pair weight equals the difference at the opposite pair."""
    rows = [0] * len(near)
    for i, adj in enumerate(near):
        group = [i, *adj]
        for j, k in combinations(group, 2):
            a, b = [h for h in group if h != j and h != k]
            if (x >> a ^ x >> b) & 1:
                rows[j] ^= 1 << k
                rows[k] ^= 1 << j
    return rows


def apply(rows, x):
    return sum(((r & x).bit_count() & 1) << i for i, r in enumerate(rows))


def transfer(near, u):
    fast, stored = ([0] * len(near) for _ in range(2))
    for h, adj in enumerate(near):
        for j in adj:
            rows = stored if (u >> h ^ u >> j) & 1 else fast
            rows[h] ^= (1 << h) | (1 << j)
    return fast, stored


def forecast(near, u, a, d, steps, mode="cross"):
    """Read the whole first response. Only the difference evolves freely."""
    fast, stored = transfer(near, u)
    difference = (d,) + free(near, u, d, steps)
    interaction = [coupling(near, x) for x in difference]
    seen = [a]
    history = 0
    for t in range(steps):
        previous = seen[t - 1] if t else a
        v = previous ^ apply(fast, seen[t]) ^ apply(stored, history)
        if mode == "cross":
            for j in range(t):
                v ^= apply(interaction[j], seen[t - 1 - j])
        elif mode == "static":
            v ^= apply(interaction[0], history)
        elif mode == "simultaneous":
            if t:
                v ^= apply(interaction[t - 1], seen[t - 1])
        elif mode != "free":
            raise ValueError("Unknown response hypothesis")
        seen.append(v)
        history ^= seen[t]
    return tuple(seen)


def solve(near, observed):
    """Return one representative only if complementary answers are the only tie."""
    basis = {}
    for row, value in observed:
        r, b = reduce_row(basis, row, value)
        if r:
            basis[r.bit_length() - 1] = r, b
        elif b:
            raise ValueError("Inconsistent observations")
    if len(basis) != len(near) - 1:
        return None
    d = 0
    for i, (r, b) in sorted(basis.items()):
        if ((r & d).bit_count() & 1) != b:
            d |= 1 << i
    return d


def infer(near, u, prefix):
    """Once A is observed, its departure from the free update is linear in D(0)."""
    fast, stored = transfer(near, u)
    mix = [coupling(near, x) for x in prefix]
    rows = [[] for _ in prefix]
    for i in range(len(near)):
        impulse = 1 << i
        D = (impulse,) + free(near, u, impulse, len(prefix) - 2)
        for t in range(1, len(prefix) - 1):
            effect = 0
            for j in range(t):
                effect ^= apply(mix[t - 1 - j], D[j])
            rows[t].append(effect)
    observed = []
    history = 0
    for t in range(len(prefix) - 1):
        previous = prefix[t - 1] if t else prefix[0]
        change = (
            previous ^ prefix[t + 1] ^ apply(fast, prefix[t]) ^ apply(stored, history)
        )
        for i in range(len(near)):
            row = sum(((v >> i) & 1) << j for j, v in enumerate(rows[t]))
            observed.append((row, change >> i & 1))
        history ^= prefix[t]
    return solve(near, observed)


def from_pairs(near, panels):
    """Use only the first two first-channel products after each launch."""
    observed = []
    for h, adj in enumerate(near):
        for other in adj:
            i, j = [k for k in adj if k != other]
            direct = (panels[i][0] >> h) & (panels[h][0] >> j) & 1
            changed = direct ^ (panels[i][1] >> j & 1)
            observed.append(((1 << h) | (1 << other), changed))
    return solve(near, observed)
