"""Localize separately signed admissions and determine which receipt amounts are fixed."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
import argparse
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
law = run_path(str(HERE / "read.py"))
q = law["WEIGHT"]


def compare(route, matrix):
    # Units below are half the admission standard. A launch is 2q, an incoming
    # handoff is -q. Coefficients separately track a perturbation to each handoff.
    source = route[0]
    ledger = Counter({source: 2 * q[source]})
    local = defaultdict(Counter)
    for u, v in zip(route, route[1:]):
        amount = -q.get(v, 0)
        ledger[u] -= amount
        ledger[v] += amount
        local[u][v] -= 1
        local[v][v] += 1
        interior = law["BALL"](v, 4)
        assert sum(ledger.values()) == 2 * q[source]
        for z in ledger.keys() - interior:
            assert ledger[z] == 0
            row = tuple(sorted((j, n) for j, n in local[z].items() if n))
            if row:
                matrix.add(row)


def free_direction(matrix):
    # Homogeneous differences between two solutions with admissions held fixed.
    # Exact sparse elimination gives a single free coordinate.
    columns = {u for row in matrix for u, _ in row}
    pivots = {}
    for entries in sorted(matrix):
        row = {u: Fraction(n) for u, n in entries}
        while row:
            u = min(row)
            scale = row[u]
            if u not in pivots:
                pivots[u] = {v: n / scale for v, n in row.items()}
                break
            for v, n in pivots[u].items():
                row[v] = row.get(v, 0) - scale * n
                if not row[v]:
                    del row[v]
    assert len(columns) == 141 and len(pivots) == 140
    (free,) = columns - pivots.keys()
    direction = {free: Fraction(1)}
    for u, row in sorted(pivots.items(), reverse=True):
        direction[u] = -sum(n * direction[v] for v, n in row.items() if v != u)
    assert all(sum(n * direction[u] for u, n in row) == 0 for row in matrix)
    return direction


def all_localized():
    """Enumerate the same legal prefixes as continuous/bounds.py, with no depth cap."""
    contacts, working, ball = (law[k] for k in ("CONTACTS", "WORKING", "BALL"))
    matrix = set()
    lengths = Counter()

    @cache
    def leaving(u, v):
        return ball(u, 4) - ball(v, 4)

    @cache
    def boundary_row(site, incoming, a, b, c):
        return tuple(
            sorted(
                (u, n)
                for u, n in zip((site, *contacts(site)), (incoming, -a, -b, -c))
                if n
            )
        )

    for source, sign in sorted(q.items()):
        ready = {}
        ledger = Counter({source: 2 * sign})
        # At an observer z, the unknown local change from varying receipt
        # weights is incoming_count*t(z) minus the three outgoing counts*t(peer).
        counts = defaultdict(lambda: [0, 0, 0, 0])

        def visit(u, depth):
            lengths[depth] += 1
            old = ready.get(u)
            for door in range(3) if old is None else (old,):
                v = contacts(u)[door]
                if not working(v):
                    continue
                weight = q.get(v, 0)
                ledger[u] += weight
                ledger[v] -= weight
                # The doubled ledger modulo three is twice the old ternary
                # inventory. Both updated endpoints remain inside the new ball.
                # All previously exterior sites still outside were already zero.
                exterior = leaving(u, v)
                if all(ledger[z] % 3 == 0 for z in exterior):
                    assert all(ledger[z] == 0 for z in exterior)
                    counts[u][door + 1] += 1
                    counts[v][0] += 1
                    for z in exterior:
                        if z in counts and any(counts[z]):
                            matrix.add(boundary_row(z, *counts[z]))
                    ready[u] = (door + 1) % 3
                    visit(v, depth + 1)
                    counts[u][door + 1] -= 1
                    counts[v][0] -= 1
                ledger[u] -= weight
                ledger[v] += weight
            if old is None:
                ready.pop(u, None)
            else:
                ready[u] = old

        visit(source, 0)
        assert not ready and all(not any(a) for a in counts.values())
        assert {u: n for u, n in ledger.items() if n} == {source: 2 * sign}

    assert len(q) == 36 and sum(lengths.values()) == 3254979 and max(lengths) == 49
    columns = {u for row in matrix for u, _ in row}
    assert len(matrix) == 588 and len(columns) == 180 and q.keys() <= columns
    assert law["rank_mod_five"](matrix) == len(columns)
    print(
        "3,254,979 legal prefixes. The 588 exterior equations have rank 180 on 180 recipients."
    )
    print(
        "With the launch signs fixed, all 36 signed receipt amounts are forced to -q(v)/2 and 144 are zero."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--all",
        action="store_true",
        help="Check every calibrated nonneutral, continuously localized launch prefix",
    )
    args = parser.parse_args()
    archive = law["EARLIER"]["prior"]["book"](HERE / "books.json.gz")
    routes = json.loads((HERE / "routes.json").read_text())
    for panel in archive:
        matrix = set()
        for fixture, case in zip(routes, panel["cases"], strict=True):
            route = law["recover"](fixture[0], fixture[-1], case, panel["roster"])
            assert list(route) == fixture
            compare(route, matrix)
        direction = free_direction(matrix)
        fixed_nonzero = {u for u, n in direction.items() if n == 0 and q.get(u, 0)}
        assert fixed_nonzero == {32674326, 32674402, 32676882}
        assert all(q[u] == 1 for u in fixed_nonzero)
    print(
        "Admission q(s), payment -q(v)/2 localizes every one of the 438 measured prefixes."
    )
    print(
        "Only one receipt-current parameter remains; payments into three positive receivers must carry -1/2."
    )
    if args.all:
        all_localized()
