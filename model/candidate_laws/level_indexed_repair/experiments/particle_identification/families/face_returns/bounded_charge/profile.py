"""Grounded ternary profiles and equal-coefficient path feasibility on two domains."""

from ast import literal_eval
from collections import Counter
from functools import cache
from hashlib import sha256
from pathlib import Path
import runpy
from struct import iter_unpack
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
PI = HERE.parents[2]
LAW = PI.parents[1]
LEVELS = runpy.run_path(str(PI / "levels.py"))
pivots = runpy.run_path(str(PI / "charge/neighbourhood/check.py"))["pivots"]
PATCH = LAW / "data/L202-321-equal-stock-original.npz"
DIGEST = "e5d72bb2418905261940c7cfcdf4a6c0548b8853fa45bbcbca634c82bbff833a"
GUIDES = ((2536, 2699, 2866, 3039, 3214), (2537, 2698, 2867, 3038, 3215))


def array_bytes(archive, name, dtype, shape):
    """Read just the two fixed, unpickled little-endian NPY 1.0 chart arrays."""
    with archive.open(name + ".npy") as f:
        assert f.read(8) == b"\x93NUMPY\x01\x00"
        size = int.from_bytes(f.read(2), "little")
        assert literal_eval(f.read(size).decode("ascii")) == {
            "descr": dtype,
            "fortran_order": False,
            "shape": shape,
        }
        return f.read()


@cache
def domains():
    assert sha256(PATCH.read_bytes()).hexdigest() == DIGEST
    with ZipFile(PATCH) as archive:
        homes = array_bytes(archive, "homes", "<U123", (3226,)).decode("utf-32le")
        names = [
            int(homes[i : i + 123].rstrip("\0")) for i in range(0, len(homes), 123)
        ]
        raw = list(iter_unpack("<iii", array_bytes(archive, "near", "<i4", (3227, 3))))
    n = len(names)
    assert len(set(names)) == n == 3226 and len(raw) == n + 1
    index = {h: i for i, h in enumerate(names)}
    protected_slots = {0, 2, 1004, 2429, 2702, 2789, 1736}
    live = {i for i in range(n) if i % 257 != 139 or i in protected_slots}
    bounded = {i: tuple(v if v in live else n for v in raw[i]) for i in sorted(live)}
    protected = LEVELS["protected"](202)

    def contacts(h):
        return tuple(LEVELS["door"](202, 2 * h, k)[0] // 2 for k in range(3))

    for i, h in enumerate(names):
        assert raw[i] == tuple(index.get(v, n) for v in contacts(h))
    physical = {h for h in names if h % 257 != 139 or h in protected}
    rows = physical | {
        v for h in physical for v in contacts(h) if v % 257 != 139 or v in protected
    }
    physical_system = [
        [index[v] for v in contacts(h) if v in physical] for h in sorted(rows)
    ]
    return names, bounded, len(physical), physical_system


def forms(bounded):
    n = 3226
    equations = [[v for v in row if v != n] for row in bounded.values()]
    echelon = pivots(equations)
    free = sorted(bounded.keys() - echelon.keys())
    coordinates = {u: {u: 1} for u in free}
    for u, row in sorted(echelon.items(), reverse=True):
        sums = Counter()
        for v, a in row.items():
            if v != u:
                for j, b in coordinates[v].items():
                    sums[j] -= a * b
        coordinates[u] = {j: c % 3 for j, c in sums.items() if c % 3}
    assert all(
        all(sum(coordinates[v].get(j, 0) for v in row) % 3 == 0 for j in free)
        for row in equations
    )
    return coordinates, len(echelon)


def study():
    names, bounded, physical_size, exterior = domains()
    coord, rank = forms(bounded)
    physical_rank = len(pivots(exterior))
    assert (len(bounded), rank, physical_size, len(exterior), physical_rank) == (
        3213,
        3182,
        3214,
        3342,
        3214,
    )
    # Opposite profiles on the two lanes. Values below specify lane zero's
    # free home coordinates. All remaining free coordinates are zero.
    chosen = {3132: -1, 3144: 1, 3218: -1}
    assert all(coord[j] == {j: 1} for j in chosen)
    q, rows, coefficients = {}, {}, {}
    for h, entry in coord.items():
        for lane in (0, 1):
            u = 2 * h + lane
            x = sum(a * chosen.get(j, 0) for j, a in entry.items()) * (1 - 2 * lane)
            q[u] = (x + 1) % 3 - 1
            rows[u] = [
                2 * v + 1 - lane if v in bounded else 2 * len(names) for v in bounded[h]
            ]
            coefficients[u] = {2 * j + lane: a for j, a in entry.items()}
    assert all(sum(q.get(v, 0) for v in row) % 3 == 0 for row in rows.values())
    assert [[q[u] for u in path] for path in GUIDES] == [[1] * 5, [-1] * 5]
    return names, rows, q, coefficients


def path_counts(rows, coefficients):
    """Count feasible simple paths up to reversal, over every two-lane meter."""
    rhs = 2 * 3226 + 1
    counts = Counter()

    def visit(path, basis):
        u = path[-1]
        row = {**coefficients[u], rhs: 2}  # linear form − 1 = 0
        while row:
            p = min(row)
            if p == rhs:
                return
            a = row[p]
            if p not in basis:
                basis = {**basis, p: {v: a * b % 3 for v, b in row.items()}}
                break
            for v, b in basis[p].items():
                c = (row.get(v, 0) - a * b) % 3
                if c:
                    row[v] = c
                else:
                    row.pop(v, None)
        if len(path) == 1 or path[0] < u:
            counts[len(path) - 1] += 1
        if len(path) < 6:
            for v in rows[u]:
                if v in rows and v not in path:
                    visit((*path, v), basis)

    for u in rows:
        visit((u,), {})
    return counts
