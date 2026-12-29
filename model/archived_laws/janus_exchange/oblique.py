"""Two predictions for a tilted reader, one using the earlier first signs."""

from collections import Counter
from hashlib import sha256
import json

from ..janus import network
from . import audit, law
from .audit import check


def transport(near, source, n):
    """Integer numerators for a row of K^n with denominator 18^n."""
    row = [int(h == source) for h in range(len(near))]
    for _ in range(n):
        row = [15 * row[h] + sum(row[j] for j in js) for h, js in enumerate(near)]
    check(sum(row) == 18**n)
    return row


def position(panels, source):
    """Each entry is only the addressed peer and the first sign."""
    current = source
    for panel in panels:
        j, x = panel[current]
        other, y = panel[j]
        if current == other and x != y:
            current = j
    return current


def counts(weight, near, start, source):
    sha = sha256()
    check(1 in network.frames.R[0])
    book_count = 128
    initial = [0] * len(near)
    if source:
        initial[0] = network.opp[0]

    def request(h, t):
        return int(t > 0)

    total = Counter()
    for trial in range(book_count):
        seed = start + trial
        books = law.settle(1, seed, initial, request, order=trial % 3)
        earlier = [
            [(b[t].reply.peer, b[t].reply.page.x) for b in books] for t in range(11)
        ]
        target = position(earlier, 0)
        shifted = near[target][0]
        # All final signs remain sealed until the two predictions and
        # the location control have been fixed.
        negative = [int(book[11].reply.page.w < 0) for book in books]
        moved = target != 0
        total["away"] += moved
        total["track"] += negative[target]
        total["track_away"] += moved * negative[target]
        total["shift"] += negative[shifted]
        total["shift_away"] += moved * negative[shifted]
        total["origin"] += negative[0]
        total["weighted"] += sum(a * b for a, b in zip(weight, negative, strict=True))
        total["negative"] += sum(negative)
        check(audit.independent(1, seed, initial, request, books) == 11)
        sha.update(bytes.fromhex(audit.digest(books)))
    total["weighted"] = str(total["weighted"])
    return dict(
        seed=start,
        count=book_count,
        source=source,
        sha256=sha.hexdigest(),
        **dict(sorted(total.items()))
    )


def survey():
    screen, bridge, _ = network.levels()[1]
    near = screen.across.tolist()
    weights = transport(near, 0, 11)
    value = sum(w * w for w in weights)
    check(value == transport(near, 0, 22)[0])
    return dict(
        atlas=bridge.mesh[0]["native_sha256"],
        overlap=str(value),
        denominator=str(18**22),
        runs=[
            counts(weights, near, 14182300, False),
            counts(weights, near, 14182500, True),
        ],
    )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
