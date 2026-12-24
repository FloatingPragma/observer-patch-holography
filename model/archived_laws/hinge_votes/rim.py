"""Read corner magnitudes from unsigned wave columns on a contact rim."""

from functools import cache
from itertools import product

from .journal import BITS, UNIT

# All triples in this file start at the emitting home's slot on the
# observed contact. The two other neighbours follow in cyclic order.
SIGNS = tuple(product((-1, 1), repeat=3))
LAUNCH = tuple(product((2, 3), repeat=6))
# If two marks are present, one might occur twice among the six new entries.
REPEATS = ((7, 8), (6, 11), (9, 10))
PRECISE = 18
FEW = 10


def local(s, h, k):
    """Three own corners followed by the opposite ones, in outgoing order."""
    slots = [(k + i) % 3 for i in range(3)]
    return tuple(int(s.homes[h, j]) for j in slots) + tuple(
        int(s.homes[s.across[h, j], (s.back[h, j] + 2) % 3]) for j in slots
    )


def sites(s, receiver, slot):
    h, k = int(s.across[receiver, slot]), int(s.back[receiver, slot])
    labels = local(s, h, k)
    for i in range(3):
        j = (k + i) % 3
        labels += local(s, s.across[h, j], s.back[h, j])[4:]
    return labels


def bins(column, bits):
    if not 0 <= bits <= BITS:
        raise ValueError("Invalid column resolution")
    step = UNIT >> bits
    return tuple((abs(x) + step // 2) // step for x in column)


def read(wave, slot, bits):
    return bins(tuple(wave[3 * ((slot + 1 - i) % 3) + slot] for i in range(3)), bits)


def rounded(x, y):
    # The receiver rounds the outgoing word before routing its sign.
    return (2 * x + y) // (2 * y)


@cache
def first(values, signs):
    q = values[:3]
    far = values[3:]
    base = 5 * sum(x * x for x in q)
    power = 4 * (base // 5) + sum(x * x for x in far)
    denom = 3 * base**2 + 2 * power**2
    lane = []
    held = []
    for i in range(3):
        opposite = (i + 1) % 3
        incoming = sum(signs) * q[i] + signs[opposite] * (far[opposite] - q[i])
        z = 2 * UNIT * (base * incoming + power * (q[i - 1] - q[(i + 1) % 3]))
        outgoing = rounded(base * z, denom)
        restore = far[0] if i == 2 else q[i]
        lane.append(restore * UNIT - signs[0] * outgoing)
        held.append(rounded(power * z, denom))
    memory = tuple(
        (q[i] * UNIT - held[(i + 1) % 3], q[i] * UNIT + held[i - 1]) for i in range(3)
    )
    return tuple(lane), memory


@cache
def short_table(bits=4):
    result = {}
    for values, signs in product(LAUNCH, SIGNS):
        word = bins(first(values, signs)[0], bits)
        result.setdefault(word, set()).add(values)
    return result


@cache
def adjacent(values, k, b):
    # In the next home the observed slot also starts at zero. The
    # orientation reverses across the shared side.
    prefix = (values[(k + 1) % 3], values[k], values[3 + k], values[(k + 2) % 3])
    cases = []
    for pair in product((2, 3), repeat=2):
        for x, y in product((-1, 1), repeat=2):
            column, _ = first(prefix + pair, (-b, x, y))
            aligned = tuple(column[(k + 1 - i) % 3] for i in range(3))
            cases.append((pair, aligned, sum(t * t for t in aligned)))
    return tuple(cases)


def extensions(values, signs, sparse):
    """Yield the six outer magnitudes, and the next *executed* column."""
    _, memory = first(values, signs)
    keep = tuple(x + y for x, y in memory)
    fixed = sum(x * x + y * y for x, y in memory)
    base = 5 * sum(x * x for x in values[:3]) * UNIT**2
    options = [adjacent(values, k, b) for k, b in enumerate(signs)]
    for (p, a, i), (q, b, j), (r, c, k) in product(*options):
        extra = p + q + r
        if sparse:
            total = sum(values) + sum(extra) - 24
            if total > 3 or (
                total == 3
                and not any(extra[l - 6] == extra[m - 6] == 3 for l, m in REPEATS)
            ):
                continue
        power = fixed + i + j + k
        den = 3 * base**2 + 2 * power**2
        column = []
        for axis in range(3):
            z = 2 * base * (base * (a[axis] + b[axis] + c[axis]) + power * keep[axis])
            column.append(rounded(z, den) - a[axis])
        # Only absolute values are read. The final common sign cancels.
        yield extra, tuple(column)


def possibilities(values, sparse):
    """One block at a time. A four-bit reception fixes this block."""
    bits = FEW if sparse else PRECISE
    if sparse and sum(values) > 14:
        return
    for signs in SIGNS:
        key = bins(first(values, signs)[0], 4)
        for extra, column in extensions(values, signs, sparse):
            yield (key, bins(column, bits)), extra


def decode(front, echo=None, sparse=False):
    """Return all positions fixed by each submitted measurement.

    Each front is a three-word unsigned bin tuple at four fractional bits.
    A second tuple, if provided, uses the declared follow-up resolution.
    """
    if echo is not None and len(front) != len(echo):
        raise ValueError("Missing paired column")
    result = {}
    blocks = {}
    table = short_table()
    for i, key in enumerate(front):
        if len(table.get(key, ())) != 1:
            raise ValueError("Unidentified first response")
        (values,) = table[key]
        if echo is None:
            result[i] = values
        else:
            blocks.setdefault(values, {}).setdefault((key, echo[i]), []).append(i)
    for values, requests in blocks.items():
        answers = {k: set() for k in requests}
        for key, extra in possibilities(values, sparse):
            if key in answers:
                answers[key].add(extra)
        for key, indices in requests.items():
            if not answers[key]:
                raise ValueError("Incompatible second response")
            tail = tuple(
                row[0] if len(set(row)) == 1 else None
                for row in zip(*answers[key], strict=True)
            )
            for i in indices:
                result[i] = values + tail
    return [result[i] for i in range(len(front))]


def pool(s, indices, decoded):
    known = {}
    for (h, k), values in zip(indices, decoded, strict=True):
        targets = sites(s, h, k)
        for v, x in zip(targets[: len(values)], values, strict=True):
            if x is None:
                continue
            if known.setdefault(v, x - 2) != x - 2:
                raise ValueError("Conflict on a shared corner")
    return known


def supports(s, h):
    """Fixed overlap of all three columns from one receiver at both readings."""
    return {
        v for k in range(3) for i, v in enumerate(sites(s, h, k)) if i not in (8, 11)
    }


def ballots(s, decoded):
    return {
        g: pool(s, [(g, k) for k in range(3)], decoded[3 * g : 3 * g + 3])
        for g in range(s.n_homes)
    }


def recover(readers, coverage, reports, visible):
    """Correct up to one faulty home, with authenticated addresses and chart.

    A receiver nominates at most one bit per covered corner. Reject ties
    or lack of a quorum. Missing reports count as abstentions.
    """
    votes = {v: [0, 0] for v in visible}
    for g in set(readers):
        record = reports.get(g, {})
        for v in coverage[g] & visible:
            bit = record.get(v)
            if type(bit) is int and bit in (0, 1):
                votes[v][bit] += 1
    answer = {}
    for v, (zeros, ones) in votes.items():
        if (zeros >= 2) == (ones >= 2):
            raise ValueError("No unique quorum for corner")
        answer[v] = int(ones >= 2)
    return answer
