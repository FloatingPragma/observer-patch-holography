"""Field costs from whole transfers, with independent grounds at the two receivers."""

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.csgraph import shortest_path
from scipy.sparse.linalg import splu

from ..... import dynamics
from .....openwave.row_26 import screen_patch


SCALE = 2**45
GAIN = 3**2/dynamics.PHASE_DENOMINATOR


def green(lap, terminals, depth):
    """The diagonal and cross voltages. Row zero is the removed ground."""
    n = len(terminals)
    solve = splu(lap.astype(float).tocsc())
    table = np.empty((n, n))
    worst = 0
    for start in range(0, n, 32):
        sl = slice(start, start+32)
        load = np.zeros((lap.shape[0], len(terminals[sl])), dtype=np.int64)
        load[terminals[sl], np.arange(len(terminals[sl]))] = 1
        trial = solve.solve(load.astype(float))
        if not (np.isfinite(trial).all() and np.max(abs(trial)) < 2**13):
            raise ValueError("Check field or integer scale")
        v = np.rint(SCALE*trial).astype(np.int64)
        residual = abs(lap @ v-SCALE*load)
        if residual.max() > 2**20 or len(load) >= 2**30:
            raise ValueError("Check current residual")
        worst = max(worst, int(residual.sum(axis=0).max()))
        table[:, sl] = v[terminals]/SCALE
    error = worst*depth/SCALE
    if np.max(abs(table-table.T)) > 2*error:
        raise ValueError("Mutual voltages disagree")
    return GAIN*(table+table.T)/2, GAIN*error


def network(data, home):
    names, links, _ = screen_patch.read()
    i, k = np.where(links >= 0)
    adjacency = coo_matrix((np.ones(len(i), dtype=np.int64), (i, links[i, k])),
                           shape=(len(names), len(names))).tocsr()
    root = np.searchsorted(names, home)
    if names[root] != home:
        raise ValueError("Unknown home")
    distance = shortest_path(adjacency, directed=False, unweighted=True, indices=root)
    active = np.isfinite(distance)
    depth = int(max(distance[active]))
    active[root] = False
    indices = np.searchsorted(names[active], data.labels)
    if not np.array_equal(names[active][indices], data.labels):
        raise ValueError("Unreached or grounded mark")
    lap = diags(np.asarray(adjacency.sum(axis=1)).ravel(), dtype=np.int64)-adjacency
    cut = lap.tocsr()[active][:, active]
    table, error = green(cut, indices, depth)
    return table, error, depth


def price(table, weight):
    if weight is None:
        return table.diagonal().copy()
    p = weight/weight.sum()
    mean = table @ p
    return table.diagonal()-2*mean+p @ mean


def calibrate(data):
    settings = dict(terminal=np.ones(len(data.labels)), occurrence=np.bincount(
        data.terminals.ravel(), minlength=len(data.labels)))
    receipts = {}
    raw = {}
    values = {}
    for home in data.homes:
        table, error, depth = network(data, home)
        raw[home] = price(table, None)
        values[home] = {k: price(table, weights) for k, weights in settings.items()}
        adjusted = np.concatenate([v-raw[home] for v in values[home].values()])
        receipts[home] = dict(depth=depth, error=error, base=float(max(0., -adjusted.min())+1),
                              direct=[float(raw[home].min()), float(raw[home].max())])
    first, second = data.homes
    margin = max(r["error"] for r in receipts.values())
    difference = max(float(max(abs(values[first][key]-values[second][key]))) for key in settings)
    if difference > 8*margin+1e-12 or 4*margin+1e-12 > 1e-6:
        raise ValueError("Check the two ground calculations")
    bills = {str(home): row for home, row in raw.items()}
    bills.update(values[first])
    return bills, values[second], dict(homes=receipts, difference=difference, error=4*margin+1e-12)
