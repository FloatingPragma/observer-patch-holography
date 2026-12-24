"""Six local clocks with a carrier chosen by the controller on a settled sphere."""

from hashlib import sha256
import json
import numpy as np
from ..hinge import law
from ..hinge.packet_clock.field import unfold, align
from ..hinge.screen import Screen
from ..hinge_corners.kernel import prepared
from ..hinge_return.rate_disks import GROUPS
from .kernel import packets

CENTRES = sum(GROUPS, ())


def opening(s, first, loaded, residue=0, *, turns=(0,) * 6):
    base = -np.sign(first[:, 0, :]).astype(np.int8)
    factor = np.ones(s.n_homes, dtype=np.int8)
    marked = np.zeros(s.n_homes, dtype=bool)
    visited = set()
    for i, centre in enumerate(CENTRES):
        chart = unfold(s, centre, 30, origin=(0, 0, 0, turns[i]))
        frame, errors = align(s, chart, base)
        if errors or visited.intersection(chart):
            raise ValueError("Detector chart conflict")
        visited.update(chart)
        for h, (x, y, side, _, _) in chart.items():
            carrier = 1
            if not side:
                a, b = x // 2, y // 2
                carrier = (-1) ** ((a + b) % 2)
                if x % 2 == y % 2 == 0 and (a - b) % 3 != residue:
                    carrier = -carrier
            factor[h] = frame[h] * carrier
            marked[h] = loaded is None or i // 3 == loaded
    op = base * factor[:, None] * factor[s.across]
    parent, _ = law.tree(s)
    cells = np.flatnonzero(parent >= 0)
    h, k = s.slot(cells, parent[cells])
    selected = marked[h] | marked[s.across[h, k]]
    i, j = h[selected], k[selected]
    op[i, j] *= -1
    op[s.across[i, j], s.back[i, j]] *= -1
    return op, sorted(visited), marked


def arrivals(s, op, length, control, digest):
    if control:
        _, books, sha = prepared(s, op, length)
        digest.append(sha)
        yield from books
        return
    stream = packets(s, op, 0, None)
    check = sha256()
    for _ in range(length):
        words, row = next(stream)
        check.update(json.dumps(words, separators=(",", ":")).encode())
        yield row
    digest.append(check.hexdigest())


def clocks(seed, control=False):
    from ..hinge_corners.kernel import contacts

    s = Screen(5)
    digest = []
    (first,) = arrivals(s, law.opening(s, seed), 1, control, digest)
    op, visited, marked = opening(s, first, int(seed == 14130252))
    stream = arrivals(s, op, 30, control, digest)
    result = [[] for _ in CENTRES]
    for t, b in enumerate(stream, 1):
        if t == 1:
            # Independent preparation check using neighbour receipts only.
            h, i, k = [v[visited, :, 0] for v in contacts(s, False)]
            total = abs(b[h, i, k]).sum(axis=1)
            if np.any(total != (5 if control else 315) * (6 + 2 * marked[visited])):
                raise ValueError("Different incident reversal count")
        if not t % 2:
            for book, c in zip(result, CENTRES, strict=True):
                book.append(int(b[c].sum()))
    return dict(
        seed=seed, control=control, pilot=digest[0], sha256=digest[1], even=result
    )


if __name__ == "__main__":
    import sys

    print(json.dumps(clocks(int(sys.argv[1]), "--control" in sys.argv), indent=2))
