"""Grounded additive responses and exact exterior-buyer decoders on the four-site star."""

from collections import defaultdict, deque
from functools import cache
from itertools import permutations, product

SITES = "NWPZ"
LEAVES = SITES[1:]
ZERO = (0, 0, 0, 0)
ALL = tuple(product(range(3), repeat=4))
MODULI = (18, 3)
GENERATORS = {"N": (3, 0), "W": (1, 1), "P": (1, -1), "Z": (7, 0)}


def charge(state):
    """Return the two hand readings, relative to the commissioned zero offsets."""
    if len(state) != 4 or any(k not in (0, 1, 2) for k in state):
        raise ValueError("Expected four door offsets in 0, 1, 2")
    result = []
    for i, modulus in enumerate(MODULI):
        n = GENERATORS["N"][i]
        leaves = [GENERATORS[u][i] for u in LEAVES]
        # Each issued job increments the payer's hand potential by q_u - q_payee.
        total = sum(n - q for q in leaves[: state[0]])
        for k, q in zip(state[1:], leaves, strict=True):
            total += (0, q - n, 2 * q - n)[k]
        result.append(total % modulus)
    return tuple(result)


def direct(sources):
    """Return the grounded response of the externally admitted source units."""
    if any(u not in SITES for u in sources):
        raise ValueError("Sources must be named N, W, P or Z")
    return tuple(
        sum(GENERATORS[u][i] for u in sources) % m for i, m in enumerate(MODULI)
    )


@cache
def step(state, donor):
    """Pay a single surplus to clearance. Return ready offsets and receiving buyer."""
    hands = list(state)
    station = SITES.index(donor)
    while True:
        k = hands[station]
        hands[station] = (k + 1) % 3
        if station == 0:
            station = k + 1
        elif k == 0:
            station = 0
        else:
            return tuple(hands), (SITES[station], k)


def reachable():
    """All settings attainable by ordinary grants from the commissioned opening."""
    seen = {ZERO}
    todo = deque([ZERO])
    while todo:
        state = todo.popleft()
        for donor in SITES:
            after, _ = step(state, donor)
            if after not in seen:
                seen.add(after)
                todo.append(after)
    return seen


def outputs(state, program):
    """Ordered (physical leaf name, exterior slot 1 or 2) after each cleared grant."""
    result = []
    for donor in program:
        state, buyer = step(state, donor)
        result.append(buyer)
    return tuple(result)


def adaptive_outputs(state):
    """Three-grant comparison; only the second grant depends on an earlier receipt."""
    state, first = step(state, "N")
    leaf, slot = first
    state, second = step(state, "N" if slot == 1 else leaf)
    _, third = step(state, "N")
    return first, second, third


@cache
def _decoder(length):
    if length not in (3, 4):
        raise ValueError("Supply four fixed-N readings or three adaptive readings")
    table = {}
    for state in ALL:
        word = outputs(state, "NNNN") if length == 4 else adaptive_outputs(state)
        assert table.setdefault(word, charge(state)) == charge(state)
    return table


def decode(word):
    """Recover both initial residues from registered fixed or adaptive buyer readings."""
    signature = tuple(tuple(pair) for pair in word)
    return _decoder(len(signature))[signature]


def ternary(state):
    return (state[0] - sum(state[1:])) % 3


def collision(cases):
    """Can a single observable value stand for two different ternary readings?"""
    table = {}
    return any(table.setdefault(reading, h) != h for reading, h in cases)


def shortest(starts):
    # Failure even to recover H is a fortiori failure to recover the full pair.
    for size in range(4):
        for program in product(SITES, repeat=size):
            assert collision((outputs(s, program), ternary(s)) for s in starts)
    # For every possible first donor there is a first buyer such that no choice
    # of second donor separates its remaining cases. This includes all depth-2 trees.
    for first in SITES:
        branches = defaultdict(list)
        for state in starts:
            after, buyer = step(state, first)
            branches[buyer].append((after, ternary(state)))
        assert any(
            all(collision((step(after, u)[1], h) for after, h in group) for u in SITES)
            for group in branches.values()
        )
    for state in starts:
        assert (
            decode(outputs(state, "NNNN"))
            == decode(adaptive_outputs(state))
            == charge(state)
        )


def main():
    # Rows impose the full-turn relations in generator order N,W,P,Z.
    matrix = ((3, -1, -1, -1), (-1, 3, 0, 0), (-1, 0, 3, 0), (-1, 0, 0, 3))
    determinant = 0
    for perm in permutations(range(4)):
        inversions = sum(i > j for k, i in enumerate(perm) for j in perm[k + 1 :])
        term = (-1) ** inversions
        for i, j in enumerate(perm):
            term *= matrix[i][j]
        determinant += term
    assert determinant == 54
    for row in matrix:
        assert all(
            sum(k * GENERATORS[u][i] for k, u in zip(row, SITES)) % m == 0
            for i, m in enumerate(MODULI)
        )
    known = reachable()
    assert len(known) == 54 and len({charge(s) for s in known}) == 54
    # A two-cycle in the last-used doors is the only excluded case on this star.
    assert known == {s for s in ALL if s[1 + (s[0] - 1) % 3] != 1}
    for state in ALL:
        a, b = charge(state)
        assert ternary(state) == -a % 3
        for donor in SITES:
            after, _ = step(state, donor)
            x, y = direct(donor)
            assert charge(after) == ((a + x) % 18, (b + y) % 3)
        for first, second in product(SITES, repeat=2):
            left, _ = step(step(state, first)[0], second)
            right, _ = step(step(state, second)[0], first)
            assert left == right
    for starts in (known, ALL):
        shortest(starts)
    assert all(len(_decoder(k)) == len(set(_decoder(k).values())) == 54 for k in (3, 4))
    assert (direct("WPZZ"), direct("NNZZ")) == ((16, 0), (2, 0))
    print(
        "54 grounded classes. Four fixed N grants or three adaptive grants recover both residues."
    )
    print(
        "No shorter fixed or adaptive buyer test recovers even the ternary reading on the reachable starts."
    )


if __name__ == "__main__":
    assert __debug__
    main()
