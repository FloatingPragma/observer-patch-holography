"""Separate station clocks on the complete purchases of CROSSED.md."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "crossed.py"))
TRIPLE = {
    (105, 405): [106, 274, 26, 634],
    (177, 405): [70, 70, 203, 697],
    (90, 426): [40, 320, 11, 669],
}


def archive(name):
    return C["READ"](HERE / (name + ".json.gz"), C["DIGESTS"][name])


def panels():
    """Read each priority separately, including local recovery from the reports."""
    for rev, (head, start, rows), marks, (extra, tail) in zip(
        (False, True),
        archive("crossed"),
        archive("crossed_reports"),
        archive("crossed_extra"),
        strict=True,
    ):
        assert head == [rev, 0, 0, 0, 113, 118] and start == [121, 122]
        pairs, grants, n3 = {}, {}, {}
        for row, report in zip(rows + extra, marks + tail, strict=True):
            p, inner, n, _ = C["trial"](row, report, start, rev)
            assert p not in pairs
            pairs[p], grants[p], n3[p] = inner, row[0], n
        assert len(pairs) == 1330
        yield rev, pairs, grants, n3


def equations(pairs):
    # Keep the column namespaces separate even for identical counts.
    for (x, y), (c, d) in pairs.items():
        yield (((0, x), 9), ((1, y), 3), ((2, c), -8))
        yield (((0, x), 3), ((1, y), 9), ((3, d), -8))


def dimension(pairs, size, rank):
    rows = list(equations(pairs))
    columns = {k for row in rows for k, _ in row}
    assert len(columns) == size and C["rank"](rows) == rank
    # Two independent offsets and the common slope in normalized units.
    basis = [{k: k[1] for k in columns}]
    for v in [(8, 0, 9, 3), (0, 8, 3, 9)]:
        basis.append({k: v[k[0]] for k in columns})
    for u, v, w in [(0, 1, 3), (1, 0, 2)]:
        z = {(u, 72): 1, (v, 552): -3, (w, 648): -3}
        violations = [
            j // 2 for j, row in enumerate(rows) if sum(t * z.get(k, 0) for k, t in row)
        ]
        if rank == 415:
            assert not violations
            basis.append(z)
        else:
            assert list(pairs).index(((72, 240), (240, 72))[u]) in violations
    for z in basis:
        assert all(sum(t * z.get(k, 0) for k, t in row) == 0 for row in rows)
    assert C["rank"]([z.items() for z in basis]) == size - rank


def checks(pairs, grants, n3):
    for j in range(5, 12):
        x, y = 24 * j, 24 * (j + 1)
        assert pairs[x, 264][0] == pairs[y, 192][0]
        assert pairs[264, x][1] == pairs[192, y][1]
    assert all((x, y) in pairs for x in (192, 264) for y in (192, 264))
    first = {p: v for p, v in pairs.items() if sum(grants[p]) == 1040}
    assert len(first) == 1327
    dimension(first, 420, 415)
    half = {(72, 240), (240, 72)}
    dimension({p: v for p, v in pairs.items() if p in first or p in half}, 422, 419)
    dimension(pairs, 422, 419)
    assert all(grants[p] == g and n3[p] == 386 for p, g in TRIPLE.items())
    # A gain-independent triangle with a local correction at 3.
    w = [n3[p] + grants[p][3] for p in TRIPLE]
    assert w == [1020, 1083, 1055]
    assert all(24 * h == 21 * x + 55 * y for (x, y), h in zip(TRIPLE, w, strict=True))
    for x, y in [(0, 0), (100, 100), (-70, 35)]:
        a, b, c = [Q(left + x, right + y) for left, right in TRIPLE]
        assert b > a > c
        assert (b - a) / (a - c) == Q(72 * (426 + y), 15 * (405 + y) + 21 * (105 + x))
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for rev, pairs, grants, n3 in panels():
        checks(pairs, grants, n3)
        print("Reversed", rev, "422 values, rank 419. At 3 all three counts are 386.")
