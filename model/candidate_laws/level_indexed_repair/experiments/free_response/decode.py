"""Compile finite receiver tables without access to the acquisitions."""

from itertools import product

# Physical register names on the calibration stencil. Other sites use a bijection.
ARMS = ((2027, 2004, 2007, 2000, 1833, 2002),
        (1835, 1900, 1903, 1896, 1873, 1898),
        (1875, 1964, 1967, 1960, 2025, 1962))
INLETS, JOINS, GATES, JOINTS, RELAYS, TRAPS = zip(*ARMS)
FAR = (1837, 1877, 2029)
DONORS = (2014, 1918, 1982)
WORDS = tuple(w for w in product("IPX", repeat=3) if "I" in w)


def marks(mode, turn):
    if mode == "blank":
        return {}
    if mode == "station":
        return dict(zip((*JOINS, JOINTS[0], INLETS[1]), (1, 2, 4, 8, 16)))
    assert mode == "source"
    return {**{v: 1 << ((i - turn) % 3) for i, v in enumerate(INLETS)},
            JOINTS[0]: 8, JOINS[1]: 16}


def write(local, incoming, reader, date=1):
    """First original, including the receiver's right to make its own copy."""
    mask, pages = local
    joined = mask | incoming[0]
    new = dict(incoming[1])
    new.update(pages)
    if mask != joined and joined.bit_count() == 2:
        new[joined] = (reader, date)
    return joined, tuple(sorted(new.items()))


def reading(word, paint, prior=(False,) * 3):
    """I sends the inlet first, P the predecessor, X pools both before issue."""
    def opening(u):
        return paint.get(u, 0), ()

    def pair(i, other):
        u = JOINTS[i]
        a, b = gates[i], other
        if word[i] == "P" or (word[i] == "X" and prior[i]):
            a, b = b, a
        first = write(opening(u), a, u)
        return first, write(first, b, u, 2)

    gates = []
    for d, j, g, *_ in ARMS:
        gates.append(write(opening(g), write(opening(j), opening(d), j), g))
    incoming = [None] * 3
    for j in range(3):
        i = (word.index("I") + j) % 3
        u, v = JOINTS[i], RELAYS[i]
        if word[i] == "I":
            first = write(opening(u), gates[i], u)
        else:
            first, both = pair(i, incoming[i])
            if word[i] == "X":
                first = both
        incoming[(i + 1) % 3] = write(opening(v), first, v)
    out = []
    for i, u in enumerate(TRAPS):
        final = pair(i, incoming[i])[1]
        exit_gate = write(gates[i], final, GATES[i], 2)
        out.append(write(opening(u), exit_gate, u))
    return tuple(out)


def assignments(word, turn):
    """Route only the payable excess. Count both possibilities at every pool."""
    out = set()
    for first in product(*["IP" if c == "X" else c for c in word]):
        arriving = [None] * 3
        for j in range(3):
            i = (first.index("I") + j) % 3
            arriving[(i + 1) % 3] = (i - turn) % 3 if first[i] == "I" else arriving[i]
        out.add(tuple(arriving[i] if c == "I" else (i - turn) % 3
                      for i, c in enumerate(first)))
    return frozenset(out)


def compile_tables(mode, prefer_ring=None, far=False):
    """One local decoder per named reader plus a joint set-valued decoder."""
    local = {u: {} for u in TRAPS + FAR}
    pooled = {}
    for turn, word in product(range(2), WORDS):
        target = assignments(word, turn if mode == "source" else 0)
        for prior in product(*[(True, False) if c == "X" else (False,) for c in word]):
            if word[2] == "X" and prefer_ring is not None and prior[2] != prefer_ring:
                continue
            obs = reading(word, marks(mode, turn), prior)
            distant = tuple(write((0, ()), x, u) for u, x in zip(FAR, obs))
            pooled.setdefault(distant if far else obs, set()).add((turn, word, target))
            if "X" not in word:
                for i, item in enumerate(obs):
                    for u, key in [(TRAPS[i], item), (FAR[i], write((0, ()), item, FAR[i]))]:
                        source = next(iter(target))[i]
                        assert local[u].setdefault(key, source) == source
    return local, pooled


def local_record(book, inverse):
    """A single observer's first receipt and retained pages, in stencil names."""
    tape, pages = book
    first = bytes.fromhex(tape)[0]
    assert 3 <= first % 8 <= 5
    return first >> 3, tuple(sorted((code, (inverse[author], credit))
                                   for code, author, credit in pages))
