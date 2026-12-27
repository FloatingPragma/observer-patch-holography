"""Sample the Janus pole by integer cancellation in the recovered table."""

from functools import lru_cache
from itertools import accumulate
from random import Random


def local_table():
    """Before any release, use only A1 face incidence in the executable labels."""
    from ..network import frames

    # Recover the unweighted port graph, without reading the sampler,
    # angular coefficients, any home address or any delivered question.
    edges = [set() for _ in frames.lean]
    for face in frames.faces:
        triple = [frames.lean.index(u) for u in face]
        for i in triple:
            edges[i].update(j for j in triple if j != i)
    return tuple(tuple(0 if i == j else 2 if j in a else 4 if a & b else 6
                       for j, b in enumerate(edges)) for i, a in enumerate(edges))


@lru_cache(maxsize=256)
def weights(table, request, depth):
    if not depth:
        return (1,)*len(table)
    old = weights(table, request, depth-1)
    signs = table[request]
    return tuple(abs(sum(n if (a < 3) == (b < 3) else -n
                         for a, b, n in zip(row, signs, old, strict=True)))
                 for row in table)


def sample(table, request, words):
    """Refine the draw and bracket the limiting bins by successive votes."""
    low, scale = 0, 1
    for blocks, word in enumerate(words):
        if not 0 <= word < 2**64:
            raise ValueError("Expected a 64-bit ticket")
        for bit in reversed(range(64)):
            low = 2*low + ((word >> bit) & 1)
            scale *= 2
            depth = 64*blocks + 64-bit
            a = tuple(accumulate(weights(table, request, depth-1), initial=0))
            b = tuple(accumulate(weights(table, request, depth), initial=0))
            for i in range(len(table)):
                if all(c[i]*scale <= low*c[-1] and (low+1)*c[-1] <= c[i+1]*scale
                       for c in (a, b)):
                    return i
    raise ValueError("Undecided sample")


def opening(table, n, seed):
    """Keep the original Janus questions and indexed independent bit streams."""
    from ..network import tape

    def draw(h, k, q):
        rng = Random(f"shared probe/{seed}/{h}/{k}")
        return sample(table, q, iter(lambda: rng.getrandbits(64), None))

    return tuple((p, tuple((q, draw(h, k, q)) for k, (q, _, _) in enumerate(slots)))
                 for h, (p, slots) in enumerate(tape(n, seed)))
