"""Distinguish a joint direction from two independent terminal work accounts."""

from functools import lru_cache

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

from .....reciprocal_seam_v4.openwave.row_26 import screen_area
from . import banks, chart

# One slice of the earlier optical survey. Ordered by the signed transverse reading.
RECTANGLE = (1597166750, 1597171832, 1597172126, 1597170254)
CAPACITY = 62


def bookings():
    data = chart.screen_inputs.read()
    names = np.array([row[0] for row in data["routes"]])
    # Use the C frame of independently integrated contact directions.
    n = np.array([chart.displacement(k) for k in names])
    x, y = n[:, 0]-1, n[:, 2]-n[:, 1]
    if n.sum(axis=1).any() or len(set(zip(x, y))) != len(x):
        raise ArithmeticError("Ambiguous leg")
    left, right = np.searchsorted(names, data["pairs"]).T
    if np.any(x[left] != x[right]):
        raise ArithmeticError("Different longitudinal readings")
    swap = y[left] > y[right]
    a, b = np.where(swap, right, left), np.where(swap, left, right)
    Y, Z = y[a]+y[b], y[b]-y[a]
    if np.any(Y % 2) or np.any(Z % 2) or min(Z) <= 0:
        raise ArithmeticError("Unresolved order")
    sites = np.column_stack((x[a], Y//2, Z//2))
    positions, _ = screen_area.lattice(data)
    if not np.array_equal(sites-sites[0], positions):
        raise ArithmeticError("Registered comparison failed")
    if not np.array_equal(abs(n[a]-n[b]).sum(axis=1), Z):
        raise ArithmeticError("Wrong lower bound on terminal separation")
    return names, y, a, b, sites


def separate(names, y, a, b):
    """Primal and dual witnesses of the least possible largest additive work error."""
    if set(a) & set(b):
        raise ValueError("One name in both roles needs separate variables")
    index = np.searchsorted(names, RECTANGLE)
    if tuple(names[index]) != RECTANGLE:
        raise ValueError("Missing pilot")
    l, m, r, s = index
    if not {(l, r), (l, s), (m, r), (m, s)} <= set(zip(a, b)):
        raise ValueError("Incomplete rectangle")
    cross = (y[m]-y[l])*(y[s]-y[r])
    if cross <= 0 or cross % 4:
        raise ArithmeticError("Unexpected contrast")
    bound = cross//4
    # f(a)+g(b) = potential[b]-potential[a]. Solve both directed inequalities.
    i, j = np.r_[a, b], np.r_[b, a]
    target = y[a]*y[b]
    cost = np.r_[target, -target]+bound
    potential = np.zeros(len(names), dtype=np.int64)
    for _ in range(len(names)):
        previous = potential.copy()
        np.minimum.at(potential, j, previous[i]+cost)
        if np.array_equal(previous, potential):
            break
    if max(abs(potential[b]-potential[a]-target)) != bound:
        raise ArithmeticError("No matching upper certificate")
    return int(bound), potential


@lru_cache(maxsize=None)
def meter(t):
    """Return twice the central price, twice the full price, and successful transfers."""
    m = CAPACITY
    if abs(t) > m:
        raise ValueError("Exhausted reservoir")
    initial = [5]*m+[0]*(2*m)+[5]*m
    stocks = initial.copy()
    fields = [0]*(len(stocks)-1)
    accumulated = 0
    history = []

    def step(edge, back):
        nonlocal accumulated
        a, b = (edge+1, edge) if back else (edge, edge+1)
        if stocks[a] != 5 or stocks[b] != 0:
            raise ArithmeticError("Broken transfer guide")
        fields[edge], price = banks.offer(5, fields[edge], back)
        accumulated += price
        stocks[a], stocks[b] = stocks[b], stocks[a]

    # Pack one more lower just past the cut. For a negative request reflect the line.
    for k in range(abs(t)):
        shift = range(2*m+k-1, 2*m-1, -1)
        bring = range(m-1-k, 2*m)
        for link in (*shift, *bring):
            edge = len(fields)-1-link if t < 0 else link
            step(edge, t < 0)
            history.append(edge)
    if fields[2*m-1] != 3*t or 18*accumulated != sum(f*f for f in fields):
        raise ArithmeticError("Missing field work")
    center = fields[2*m-1]**2//9
    full = int(2*accumulated)
    for edge in reversed(history):
        step(edge, t >= 0)
    if accumulated or any(fields) or stocks != initial:
        raise ArithmeticError("Unreturned apparatus")
    return center, full, len(history)


def intervals(names, a, b, depth):
    """Shortest enrolled paths inside the registered cut, in bounded batches."""
    keys, links, _ = chart.screen_patch.read()
    home = np.searchsorted(keys, names)
    if not np.array_equal(keys[home], names):
        raise ArithmeticError("Unregistered endpoint")
    i, axis = np.where(links >= 0)
    network = csr_matrix((np.ones(len(i)), (i, links[i, axis])), shape=(len(keys),)*2)
    starts, group = np.unique(a, return_inverse=True)
    counts = np.full(len(a), np.inf)
    for k in range(0, len(starts), 20):
        select = (group >= k) & (group < k+20)
        paths = dijkstra(network, indices=home[starts[k:k+20]], unweighted=True)
        counts[select] = paths[group[select]-k, home[b[select]]]
    if not np.isfinite(counts).all() or np.any(counts < 2*depth) or np.any(counts % 2):
        raise ArithmeticError("Path inequality or parity")
    return counts.astype(int)


def report():
    names, y, a, b, sites = bookings()
    optimum, _ = separate(names, y, a, b)
    x, Y, Z = sites.T
    counts = intervals(names, a, b, Z)
    extra = counts-2*Z
    amounts = np.column_stack((y[a]+y[b], y[a], y[b]))
    table = {int(k): meter(int(k)) for k in np.unique(amounts)}
    receipts = np.array([[table[k] for k in row] for row in amounts])
    center, full, moves = receipts.transpose(2, 0, 1)
    response = center @ [1, -1, -1]
    if not np.array_equal(response, 2*(Y**2-Z**2)):
        raise ArithmeticError("Joint reader failed")
    if np.array_equal(full @ [1, -1, -1], response):
        raise ArithmeticError("Untallied work")
    # Recover the missing coordinate from measured product and common sum.
    square = Y**2-response//2
    if not np.array_equal(square, Z**2):
        raise ArithmeticError("Ordered depths differ")
    return dict(pairs=len(a), left=len(set(a)), right=len(set(b)),
                centers=len(set(zip(x, Y))), locations=len(set(zip(x, Y, square))),
                depth=(int(min(Z)), int(max(Z))), additive_error=optimum,
                contacts=(int(min(counts)), int(max(counts)), int(sum(counts))),
                excess=(int(min(extra)), int(max(extra))),
                settings=len(table), peak_supply_twice=int(max(full.sum(axis=1))),
                peak_transfers=int(max(moves.sum(axis=1))))


if __name__ == "__main__":
    print(report())
