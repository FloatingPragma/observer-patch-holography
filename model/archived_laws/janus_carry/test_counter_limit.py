"""A finite witness against lengthening a counter that only hears disagreements."""

from .trial import neighbours

MARKS = {8, 9, 22, 32, 35, 36, 73, 79}
REACH = (
    (23, 37),
    (22, 32),
    (0, 1),
    (61, 70),
    (9, 36),
    (69, 70),
    (32, 22),
    (0, 2),
    (16, 17),
    (77, 75),
)
CYCLES = (
    (26, 40, 69),
    (66, 74, 70),
    (10, 38, 32),
    (22, 37, 54),
    (2, 20, 73),
    (3, 23, 32),
)

# A position in this integer denotes one function from occurrence number to
# the binary response. The opening can consume one occurrence before launch.
COUNT = 1 << 11
ALL = (1 << COUNT) - 1
OUTPUT = tuple(
    sum(((word >> k) & 1) << word for word in range(COUNT)) for k in range(11)
)


def arrivals(near, source):
    """Parallel truth tables. Return the cumulative detections at each home."""
    future = {}
    for i, links in enumerate(near):
        for j in links:
            if i < j:
                used = int((i in MARKS) != (j in MARKS))
                future[i, j] = OUTPUT[used : used + 10]
    previous = current = [ALL if h == source else 0 for h in range(len(near))]
    seen = [[0] * len(near)]
    for _ in range(10):
        following = previous.copy()
        for (i, j), bits in future.items():
            mismatch = current[i] ^ current[j]
            fired = mismatch & bits[0]
            following[i] ^= fired
            following[j] ^= fired
            # Consume a bit only in the rules with a disagreement on this edge.
            future[i, j] = tuple(
                a ^ ((a ^ b) & mismatch)
                for a, b in zip(bits[:-1], bits[1:], strict=True)
            )
        previous, current = current, following
        seen.append([a | b for a, b in zip(seen[-1], current, strict=True)])
    return seen


def before(seen, a, b, c):
    """At b, did the response from a come strictly before that from c?"""
    answer = 0
    for early, late in zip(seen[a], seen[c], strict=True):
        answer |= early[b] & ~late[b]
    # Require both to arrive. Silence never establishes an order.
    return answer & seen[c][-1][b]


def test_any_disagreement_count():
    near = neighbours(1)
    sources = {a for a, _ in REACH} | {h for cycle in CYCLES for h in cycle}
    seen = {a: arrivals(near, a) for a in sources}
    keep = ALL
    for a, b in REACH:
        assert a != b and (b in near[a] or set(near[a]).intersection(near[b]))
        keep &= seen[a][-1][b]
    assert len(sources) == 22 and keep.bit_count() == 1168
    for (a, b, c), expected in zip(CYCLES, (656, 400, 280, 184, 152, 128), strict=True):
        cycle = before(seen, a, b, c) & before(seen, b, c, a) & before(seen, c, a, b)
        keep &= ~cycle
        assert keep.bit_count() == expected
    assert keep == OUTPUT[0] & OUTPUT[1] & OUTPUT[2] & OUTPUT[3]
