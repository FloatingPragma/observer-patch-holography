"""An integer comparison for all initial directions, using six subdivisions per block."""

from pathlib import Path
from runpy import run_path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu


HERE = Path(__file__).resolve().parent
DEPTH = 6
N = 4**DEPTH
UNIT = 10**8
# Ceilings proposed at the outer contacts, in order of distance from a corner.
# The same entry is used on both ends of a shared edge. All inequalities below
# are checked on integers. The solver is only a way of finding those integers.
EDGE = (
    (1509.68538018, 1507.68701626, 1503.71027377, 1497.82763080,
     1490.19717334, 1481.08250348, 1470.85821363, 1460.01833134,
     1449.97068229, 1439.40755469, 1428.22707455, 1416.47914932,
     1404.14364542, 1391.10872497, 1377.17894462, 1362.09412970,
     1345.55002376, 1327.21599612, 1306.74804523, 1283.79775096,
     1258.02024820, 1229.08812232, 1196.72739643, 1160.82015371,
     1121.72320830, 1085.00010853, 1048.12570313, 1014.81288068,
     994.57819029, 980.97898024, 971.94752915, 967.03892416),
    (2309.04989682, 2307.04990458, 2303.05009714, 2297.05131199,
     2289.05586252, 2279.06862358, 2267.09840548, 2253.15979223,
     2237.27606593, 2219.48523730, 2199.85658034, 2178.81579027,
     2155.85589562, 2130.82682826, 2103.67681190, 2074.36913652,
     2042.87214050, 2009.16047125, 1973.22629482, 1935.10734131,
     1894.95357621, 1853.20385971, 1813.01104149, 1772.65249190,
     1731.54064689, 1696.43013348, 1672.14446569, 1649.03466841,
     1626.31685608, 1605.62256814, 1586.66701715, 1571.43082996),
)
CAP = (1510, 2310)


def block(depth=DEPTH):
    """Interior contacts and boundary segment numbers in subdivision order."""
    coords = run_path(str(HERE / "intervals.py"))["cell_coordinates"](depth)
    width, count = 2**depth, 4**depth
    lookup = {tuple(x): i for i, x in enumerate(coords)}
    orientation = 1 - 2 * (coords.sum(axis=1) % 2)
    steps = orientation[:, None, None] * np.eye(3, dtype=int)[None, :, :]
    adjacent = (coords[:, None, :] + steps).reshape(-1, 3)
    sides = np.array([lookup.get(tuple(x), count) for x in adjacent]).reshape(count, 3)
    boundary, side = np.where(sides == count)
    assert len(boundary) == 3 * width
    assert np.all(coords[boundary, side] == 0)
    segment = coords[boundary, (side + 1) % 3]
    assert all(sorted(segment[side == i]) == list(range(width)) for i in range(3))
    return sides, boundary, np.minimum(segment, width - 1 - segment)


def verify(sides, boundary, edges, pins, values, cap):
    """Check all columns. Column j may restore just the j-th collecting home."""
    assert values.dtype == np.int64 and values.shape[0] == N
    assert 0 <= values.min() and values.max() <= cap * UNIT
    assert edges.dtype == np.int64 and edges.min() >= 0 and edges.max() <= cap * UNIT
    assert np.all(values[boundary] <= edges[:, None])
    balance = 3 * values
    for side in sides.T:
        inside = side < N
        balance[inside] -= values[side[inside]]
    np.subtract.at(balance, boundary, edges[:, None])
    drain = np.zeros_like(values, dtype=bool)
    drain[pins] = True
    if values.shape[1] > 1:
        assert values.shape[1] == len(pins)
        drain[pins, np.arange(len(pins))] = False
    assert not values[drain].any()
    assert balance[~drain].min() >= UNIT


def bounds():
    sides, boundary, segment = block()
    i, j = np.where(sides < N)
    adj = sparse.csc_matrix((np.ones(len(i)), (i, sides[i, j])), shape=(N, N))
    assert (adj != adj.T).nnz == 0
    solve = splu(3 * sparse.eye(N, format="csc") - adj).solve
    edges = np.rint((np.asarray(EDGE)[:, segment] * 1.00001 + 0.15) * UNIT).astype(np.int64)
    rhs = np.full((N, 2), 1.00001)
    np.add.at(rhs, boundary, edges.T / UNIT)
    free = solve(rhs)
    cases = [0, 0]
    for residue in range(257):
        pins = np.arange(residue, N, 257)
        # With no pins the same matrix serves every block. The harmonic
        # columns interpolate prescribed data on these pins and vanish outside.
        rhs = np.zeros((N, len(pins)))
        rhs[pins, np.arange(len(pins))] = 1
        green = solve(rhs)
        inverse = np.linalg.inv(green[pins])
        harmonic = green @ inverse
        fixed = free - harmonic @ free[pins]
        # Release each pin in turn. Only its own point source must disappear.
        rise = (inverse @ free[pins, 1]) / inverse.diagonal()
        released = fixed[:, 1, None] + harmonic * rise
        for k, proposal in enumerate((fixed[:, :1], released)):
            assert np.isfinite(proposal).all() and np.abs(proposal).max() < 3000
            values = np.rint(proposal * UNIT).astype(np.int64)
            verify(sides, boundary, edges[k], pins, values, CAP[k])
            cases[k] += values.shape[1]
    assert cases == [257, N]
    return cases


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print("Checked blocks", bounds())
    print("Issue ceilings", [15 * v for v in CAP])
