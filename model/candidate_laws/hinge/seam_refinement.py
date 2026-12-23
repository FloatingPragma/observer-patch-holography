"""Transport a signed question along any descendant segment of its own seam.

Roles belong to the two parent patches. The boundary child used for one
post need not service the next. A patch retains the signed memory.
"""

from . import memory
from .meaning import move_counts, transport
from .signed_service import PATCH


def segment(levels, sender, other, halves):
    """Return the two local slots and cells reached by an oriented seam address."""
    if len(levels) != len(halves) + 1:
        raise ValueError("One half choice per refinement")
    i, j = sender, other
    k = list(levels[0].across[i]).index(j)
    for fine, bit in zip(levels[1:], halves):
        if bit not in (0, 1):
            raise ValueError("Invalid half")
        i, k = 4 * i + (k + bit) % 3, 2 * bit
        g = int(fine.across[i, k])
        if g // 4 != j:
            raise ValueError("Wrong incident patch")
        j = g
    return i, k, j, int(levels[-1].back[i, k])


def rotations(levels, cmd, halves):
    """Express the two marked axes in the cyclic frames of the actual child slots."""
    s = levels[0]
    i, j = cmd.sender, cmd.other
    _, a, _, b = segment(levels, i, j, halves)
    k = list(s.across[i]).index(j)
    shifts = [0] * len(PATCH)
    shifts[PATCH.index(i)] = (a - k) % 3
    shifts[PATCH.index(j)] = (b - int(s.back[i, k])) % 3

    def charts(factor):
        words = ["XYZ"[r:] + "XYZ"[:r] for r in [(factor * d) % 3 for d in shifts]]
        return [str.maketrans("IXYZ", "I" + w) for w in words]

    return charts(1), charts(-1)


def ask(levels, counts, cmd, halves, coin):
    """Re-express the ledger, apply the actual check, and read it back at the patch."""
    forward, inverse = rotations(levels, cmd, halves)
    moved = move_counts(forward, counts)
    question = transport(forward, cmd.query())
    if cmd.axis == "*":
        _, a, _, b = segment(levels, cmd.sender, cmd.other, halves)
        assert question[PATCH.index(cmd.sender)] == "XYZ"[a]
        assert question[PATCH.index(cmd.other)] == "XYZ"[b]
    p = memory.chance(moved, question)
    draw = coin.randrange(p.denominator) if p.denominator > 1 else 0
    sign = 1 if draw < p.numerator else -1
    return sign, move_counts(inverse, memory.check(moved, question, sign))
