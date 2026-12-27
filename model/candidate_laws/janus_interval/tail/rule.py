"""Keep immediate sensitivity, then react to two changes in succession."""

from .. import law


def settle(level, seed, launch, sender=None, positions=(1,), control=False):
    memory = {}

    def decide(h, j, bit):
        # The last comparison and the length of its alternating run (capped).
        last, span = memory.get((h, j), (bit, 0))
        memory[h, j] = bit, min(2, span+1) if last != bit else 0
        return bit ^ (span == 2)

    return law.settle_with(level, seed, seed % 3, launch, False, sender,
                           None if control else decide, positions)
