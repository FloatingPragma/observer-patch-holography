"""Read the entire past of each writer from immutable parent receipts."""

from collections import Counter
from itertools import combinations


def read(heads, *, comparisons=False):
    # A serial number is local to one journal. Never compare two serial numbers
    # to decide whether an event preceded another at a different journal.
    result = {}
    seen = {}
    visited = set()
    releases = {}
    pages = {}

    def visit(entry):
        h, t = key = (entry.address, entry.position)
        if entry in visited:
            return result[key]
        record = entry.fresh, tuple((p.address, p.position) for p in entry.parents)
        if seen.setdefault(key, record) != record:
            raise ValueError("Conflicting copies of an entry")
        if not entry.fresh or len(dict(entry.fresh)) != len(entry.fresh):
            raise ValueError("Empty publication or repeated address")
        received = 0
        for origin, packet in entry.fresh:
            if releases.setdefault(origin, packet) != packet:
                raise ValueError("Disagreement on seal")
            if not packet or len(dict(packet)) != len(packet):
                raise ValueError("Empty packet or repeated author")
            for author, page in packet:
                if pages.setdefault(author, page) != page:
                    raise ValueError("Disagreement on page")
            received |= 1 << origin
        if not t:
            if entry.parents or received != 1 << h:
                raise ValueError("Invalid launch")
            past = received
        else:
            assert len(entry.parents) == 4 and entry.parents[0].address == h
            assert all(p.position == t-1 for p in entry.parents)
            prior = visit(entry.parents[0])
            past = prior
            for parent in entry.parents[1:]:
                past |= visit(parent)
            if received != past ^ prior:
                raise ValueError("Incomplete history")
        visited.add(entry)
        result[key] = past
        return past

    for head in heads:
        visit(head)
    if comparisons:
        # A first-contact source occurs at both the writer and its questioner.
        # Interpret the same frozen entry without dropping the peer's copy.
        inbound = {i: sum(1 << author for author, _ in packet)
                   for i, packet in releases.items()}

        def expand(mask):
            joined = 0
            while mask:
                bit = mask & -mask
                joined |= inbound[bit.bit_length()-1]
                mask ^= bit
            return joined

        return {key: expand(mask) for key, mask in result.items()}
    return result


def shared(left, right, *, comparisons=False):
    read([left, right])  # Check the signed copies together before taking the intersection.
    a, b = (read([head], comparisons=comparisons) for head in (left, right))
    common = a.keys() & b.keys()
    if any(a[k] != b[k] for k in common):
        raise ValueError("Disagreement on sources")
    return {k: a[k] for k in common}


def pairs(events, marks):
    selected = sum(1 << m for m in marks)
    return {m for past in events.values() if (m := selected & past).bit_count() == 2}


def census(events, addresses):
    """Transpose the table so each intersection tests every entry in parallel."""
    rows = sorted(set(events.values()))
    seen = [sum(1 << i for i, mask in enumerate(rows) if mask >> h & 1)
            for h in addresses]
    counts = Counter()
    for a, b, c, d, e in combinations(seen, 5):
        total = sum(bool(x & y & ~(u | v | w)) for x, y, u, v, w in (
            (a, b, c, d, e), (a, c, b, d, e), (a, d, b, c, e), (a, e, b, c, d),
            (b, c, a, d, e), (b, d, a, c, e), (b, e, a, c, d),
            (c, d, a, b, e), (c, e, a, b, d), (d, e, a, b, c),
        ))
        counts[total] += 1
    return {str(k): counts[k] for k in sorted(counts)}
