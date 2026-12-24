"""Infer contact comparisons from the recorded response, with the first words hidden."""

from .law import field


def parity(n):
    return n.bit_count() & 1


def mask(h, y, near):
    # Contacts of h with different readings, encoded by the other endpoints.
    return sum(1 << j for j in near[h] if ((y >> h) ^ (y >> j)) & 1)


def row(h, y, near):
    diff = mask(h, y, near)
    return diff ^ (parity(diff) << h)


def signals(books):
    return tuple(
        sum(int(field(entry.reply) < 0) << h for h, entry in enumerate(group))
        for group in zip(*books, strict=True)
        if group[0].reply is not None
    )


def advance(near, x, y, u, *, immediate=False, frozen=False):
    for h in range(len(near)):
        hit = parity(mask(h, y, near)) if immediate else parity(u & row(h, y, near))
        x ^= hit << h
    return y, x, u if frozen else u ^ y


def forecast(near, opening, launch, length, **options):
    x = y = launch
    u = opening
    result = []
    for _ in range(length):
        x, y, u = advance(near, x, y, u, **options)
        result.append(y)
    return tuple(result)


def local(replies, inbox):
    """One home's products up to the test and direct receipts through the test."""
    x = replies[0]
    history = 0
    possible = set(range(8))
    for t, (y, heard) in enumerate(zip(replies, inbox, strict=True)):
        d = sum(int(z != y) << i for i, z in enumerate(heard))

        def guess(m):
            return x ^ parity((m ^ history) & d)

        if t == len(replies) - 1:
            return possible, {guess(m) for m in possible}, x ^ parity(d)
        possible = {m for m in possible if guess(m) == replies[t + 1]}
        history ^= d
        x = y
    raise ValueError("Empty reading")


def reduce_row(basis, key, val):
    while key:
        pivot = key.bit_length() - 1
        if pivot not in basis:
            break
        r, b = basis[pivot]
        key ^= r
        val ^= b
    return key, val


def infer(near, prefix):
    """Return all linear constraints on the opening, without choosing a solution."""
    basis = {}
    prior = prefix[0]
    history = 0
    for y, z in zip(prefix[:-1], prefix[1:], strict=True):
        for h in range(len(near)):
            key = row(h, y, near)
            val = ((prior ^ z) >> h & 1) ^ parity(key & history)
            k, b = reduce_row(basis, key, val)
            if k:
                basis[k.bit_length() - 1] = (k, b)
            elif b:
                raise ValueError("Inconsistent history")
        prior = y
        history ^= y
    return basis, history


def blind(near, prefix, length):
    basis, history = infer(near, prefix)
    x, y = prefix[-2:]
    result = []
    for _ in range(length):
        z = x
        for h in range(len(near)):
            equation = row(h, y, near)
            k, b = reduce_row(basis, equation, parity(equation & history))
            if k:
                return len(basis), tuple(result)
            z ^= b << h
        result.append(z)
        history ^= y
        x, y = y, z
    return len(basis), tuple(result)


def paths(near, a):
    return [(b, c) for b in near[a] for c in near[b] if c != a]


def senders(near):
    """Greedy rank gain on visible edges, breaking ties by address."""
    selected = []
    basis = {}

    def with_sender(a):
        test = basis.copy()
        for b, c in paths(near, a):
            r, _ = reduce_row(test, (1 << b) | (1 << c), 0)
            if r:
                test[r.bit_length() - 1] = (r, 0)
        return test

    while len(basis) < len(near) - 1:
        a = max(range(len(near)), key=lambda i: len(with_sender(i)))
        updated = with_sender(a)
        if len(updated) == len(basis):
            raise ValueError("Disconnected measured contacts")
        basis = updated
        selected.append(a)
    return selected


def restore(near, measurements):
    """Match paired binary answers at distance two. Fix one immaterial sign."""
    adjacent = [[] for _ in near]
    for a, (first, second) in measurements.items():
        for b, c in paths(near, a):
            bit = first[c] ^ second[c]
            adjacent[b].append((c, bit))
            adjacent[c].append((b, bit))
    seen = {0: 0}
    queue = [0]
    for i in queue:
        for j, bit in adjacent[i]:
            x = seen[i] ^ bit
            if j not in seen:
                queue.append(j)
                seen[j] = x
            elif seen[j] != x:
                raise ValueError("Contact comparisons disagree around a cycle")
    if len(seen) != len(near):
        raise ValueError("Missing component")
    return sum(x << i for i, x in seen.items())
