"""Binary location codes for restored directed tests on Duet L0."""

from .. import candidate

# Each star joins its centre to two opposite-sign leaves.
_POSITIVE = (
    (2, 1, 3), (4, 0, 7), (16, 6, 11), (1, 2, 5),
    (3, 4, 8), (19, 9, 14), (8, 17, 18),
)
_NEGATIVE = (
    (10, 11, 15), (12, 13, 17), (15, 5, 10),
    (16, 6, 7), (13, 12, 18), (19, 9, 14),
)
_SIGNS = tuple((i, s) for i in range(20) for s in (1, -1))


def fixed(include_empty=True):
    """Test i→j for a positive at i or a negative at j."""
    out = tuple((i, j) for i, a, b in _POSITIVE for j in (a, b))
    into = tuple((i, j) for j, a, b in _NEGATIVE for i in (a, b))
    return out + into + (((0, 1),) if include_empty else ())


def _bits(state, tests):
    return tuple(state in ((i, 1), (j, -1)) for i, j in tests)


def decode(bits, include_empty=True):
    """Return (home, sign), or None for an allowed empty record."""
    tests, word = fixed(include_empty), tuple(bits)
    for state in _SIGNS + ((None,) if include_empty else ()):
        if _bits(state, tests) == word:
            return state
    raise ValueError("No allowed opening gives this directed test record")


# Matched neighbours a,b and an alternate neighbour for each endpoint.
_PAIRS = (
    (0, 1, 4, 2), (2, 3, 1, 4), (4, 7, 3, 17), (5, 19, 1, 9),
    (9, 18, 2, 8), (8, 17, 18, 12), (6, 15, 16, 10),
    (11, 16, 12, 7), (10, 14, 11, 13), (12, 13, 11, 14),
)


def adaptive(probe):
    """Locate a promised sign using a restored binary probe(i, j)."""
    groups = [(a, b, c) for a, b, c, _ in _PAIRS]
    groups += [(b, a, d) for a, b, _, d in _PAIRS]
    for index, (i, j, other) in enumerate(groups):
        if index == len(groups) - 1 or probe(i, j):
            return (i, 1) if probe(i, other) else (j, -1)


def verify():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    edges = {tuple(pair) for pair in candidate.graph()[0].pair.tolist()}
    counts = {}
    for empty in (False, True):
        tests = fixed(empty)
        assert all(tuple(sorted(pair)) in edges for pair in tests)
        for state in _SIGNS + ((None,) if empty else ()):
            assert decode(_bits(state, tests), empty) == state
        # One isolated sign is allowed only without the empty case.
        # Every nontrivial component needs at least three signed vertices.
        covered = 40 if empty else 39
        assert len(tests) == covered - covered // 3
        counts["fixed_with_empty" if empty else "fixed_one_sign"] = len(tests)
    assert decode([0] * 26, False) == (0, 1)

    def length(state):
        calls = []

        def probe(i, j):
            assert tuple(sorted((i, j))) in edges
            calls.append((i, j))
            return state in ((i, 1), (j, -1))

        assert adaptive(probe) == state
        return len(calls)

    worst = max(map(length, _SIGNS))
    # After 18 misses at least four candidates remain for the final bit
    # of any proposed 19-test strategy.
    assert worst == 20 and len(_SIGNS) - 2 * (worst - 2) > 2
    return dict(**counts, adaptive_one_sign=worst, signed_cases=len(_SIGNS))
