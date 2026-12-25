"""Recover an erased local clock trace using only neighbours' own products."""

from itertools import combinations


def last_two(word):
    """Two predictions from one home's first nine difference readings."""
    if len(word) != 9:
        raise ValueError("Nine readings required")
    return (
        sum(word[i] for i in (0, 1, 2, 4, 5, 7, 8)) % 2,
        word[0] ^ word[1] ^ word[8],
    )


def recover(peers):
    """Three neighbours, positions 0 through 8. Equal openings on 80 homes."""
    if len(peers) != 3 or any(len(w) != 9 for w in peers):
        raise ValueError("Need three prefixes of length nine")
    # Provisional solution with missing launch set to zero.
    seen = [0, 0]
    for a, b, c in zip(*peers, strict=True):
        seen.append(seen[-1] ^ seen[-2] ^ a ^ b ^ c)
    prefix = tuple(seen[1:10])
    initial = seen[10] ^ last_two(prefix)[0]
    # The unknown launch contributes the homogeneous sequence 1,0,1,...
    prefix = tuple(x ^ (initial if i % 3 != 1 else 0) for i, x in enumerate(prefix))
    return prefix + last_two(prefix)


def compare(near, delta):
    errors = 0
    for i, adj in enumerate(near):
        peers = tuple(tuple(v >> j & 1 for v in delta[:9]) for j in adj)
        observed = tuple(v >> i & 1 for v in delta)
        errors += sum(x != y for x, y in zip(observed, recover(peers), strict=True))
    return errors


def rank(rows):
    basis = {}
    for x in rows:
        while x:
            col = x.bit_length() - 1
            if col not in basis:
                basis[col] = x
                break
            x ^= basis[col]
    return len(basis)


def ambiguity(near):
    """Count independent local bits still free at fixed readings of two peers."""
    # Push coefficient rows forward by the local recurrence on all 80 inputs.
    rows = [[1 << i] for i in range(len(near))]
    for t in range(10):
        for i, (a, b, c) in enumerate(near):
            x = rows[i]
            x.append(x[max(t - 1, 0)] ^ x[t] ^ rows[a][t] ^ rows[b][t] ^ rows[c][t])
    for i, adj in enumerate(near):
        for a, b in combinations(adj, 2):
            heard = rows[a] + rows[b]
            yield rank(heard + rows[i]) - rank(heard)


def launch(immediate, peer, other):
    """Solve the chosen neighbour's first equation containing the erased bit."""
    if len(other) != 2:
        raise ValueError("Two other contacts required")
    if immediate:
        # The peer repeats its own launch and uses the current fast inputs.
        d = peer[1]
        for fast, x in other:
            if fast:
                d ^= peer[0] ^ x
    else:
        # At position two the missing launch enters via stored differences.
        d = peer[2]
        for fast, x in other:
            d ^= peer[int(fast)] ^ x
    return d


def restore(d, peers):
    """Only the launch and the three neighbours' own difference prefixes."""
    own = [d, d]
    for t, values in enumerate(zip(*(w for _, w in peers), strict=True)):
        value = own[t]
        for (fast, trace), x in zip(peers, values, strict=True):
            if fast:
                value ^= own[t + 1] ^ x
            else:
                for r in range(t):
                    value ^= own[r + 1] ^ trace[r]
        own.append(value)
    return tuple(own[1:])


def measures(near, u, delta):
    """Erase each entire difference trace, retaining opening copies."""

    def fast(i, j):
        return not ((u >> i ^ u >> j) & 1)

    def read(j, t):
        return delta[t] >> j & 1

    correct = 0
    for i, adj in enumerate(near):
        peers = [
            (fast(i, j), tuple(read(j, t) for t in range(len(delta) - 1))) for j in adj
        ]
        launches = []
        for j, (immediate, peer) in zip(adj, peers, strict=True):
            other = tuple(
                (fast(j, k), read(k, int(not immediate and fast(j, k))))
                for k in near[j]
                if k != i
            )
            launches.append(launch(immediate, peer, other))
        assert len(set(launches)) == 1
        found = restore(launches[0], peers)
        assert found == tuple(read(i, t) for t in range(len(delta)))
        correct += len(found)
    return correct


def reduce_row(basis, x):
    for i in sorted(basis, reverse=True):
        if x >> i & 1:
            x ^= basis[i]
    return x


def witness_counts(near, u):
    """Minimum extra individual readings for each erasure, among two-hop homes."""
    rows = [[1 << i] for i in range(len(near))]
    for t in range(10):
        for i, adj in enumerate(near):
            v = rows[i][max(t - 1, 0)]
            for j in adj:
                for r in (range(t) if (u >> i ^ u >> j) & 1 else [t]):
                    v ^= rows[i][r] ^ rows[j][r]
            rows[i].append(v)
    counts = [0, 0, 0]
    for h, adj in enumerate(near):
        basis = {}
        for j in adj:
            for x in rows[j]:
                r = reduce_row(basis, x)
                if r:
                    basis[r.bit_length() - 1] = r
        missing = reduce_row(basis, 1 << h)
        if not missing:
            counts[0] += 1
            continue
        extra = {
            reduce_row(basis, x)
            for j in adj
            for k in near[j]
            if k != h
            for x in rows[k]
        }
        if missing in extra:
            counts[1] += 1
        else:
            assert any(missing ^ v in extra for v in extra)
            counts[2] += 1
    return counts
