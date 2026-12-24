"""What can be forecast before the first allocation?"""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

from . import meters

HORIZONS = (2, 4, 8)
NAMES = ('return', 'beyond_neighbor', 'distant', 'order')


def local_layers(partners):
    """Average endpoints in local appointment order using only the address chart."""
    n = len(partners)
    edges = [(i, j) for i, row in enumerate(partners) for j in row if i < j]
    used = np.zeros(n, int)
    remaining = set(edges)
    while remaining:
        layer = [(i, j) for i, j in remaining
                 if partners[i][used[i]] == j and partners[j][used[j]] == i]
        if not layer:
            raise ValueError('incompatible appointments')
        i, j = np.asarray(layer).T
        yield i, j
        used[i] += 1
        used[j] += 1
        remaining.difference_update(layer)
    if not np.all(used == 3):
        raise ValueError('incomplete homes')


def forecast(partners, initial):
    """No load comparison, future record length or meter value enters."""
    n = len(partners)
    step = np.eye(n)
    layers = list(local_layers(partners))
    edges = np.concatenate(layers, axis=1)
    graph = csr_matrix((np.ones(edges.shape[1]), tuple(edges)), shape=(n, n))
    dist = shortest_path(graph, directed=False, unweighted=True)
    for i, j in layers:
        step[i] = step[j] = .5*(step[i]+step[j])
    # Column i retains paths inside i's one-contact neighborhood.
    near = np.eye(n)
    results = {}
    for k in range(1, max(HORIZONS)+1):
        for i, j in layers:
            avg = .5*(near[i]+near[j])
            near[i] = avg*(dist[i] <= 1)
            near[j] = avg*(dist[j] <= 1)
        if k in HORIZONS:
            transition = np.linalg.matrix_power(step, k)
            mean = transition@initial
            weights = np.stack([(transition.diagonal()-8.**(-k))*initial,
                                (transition.diagonal()-near.diagonal())*initial,
                                (transition*(dist >= 3))@initial,
                                mean-transition.T@initial])
            work = weights@transition
            proxy = .5*np.sum(weights**2-work**2, axis=1)
            results[k] = (mean, weights, proxy)
    return step, results


def measure(partners, initial, closes, meter, outward):
    """Apply precomputed weights to the last available local close up to the cut."""
    step, fixed = forecast(partners, initial)
    out = []
    for k, (mean, weights, proxy) in fixed.items():
        labels = min(k, len(closes))
        # A stopped history contributes a different linear functional of
        # its own final report. No new transfers or readings are added.
        terminal = weights.copy()
        noise = np.zeros(len(weights))
        for j in range(k):
            noise = np.maximum(noise, 3*np.sum((terminal@outward)**2, axis=1))
            if j == k-labels:
                on_record = terminal
            terminal = terminal@step
        if not labels:
            raise ValueError('no opening')
        measured = initial+outward@meter[labels-1]
        delta = weights@mean
        norm = np.sum(weights**2, axis=1)
        out.append(np.stack([norm, on_record@closes[labels-1]-delta,
                             on_record@measured-delta, proxy, proxy+noise], axis=1))
    return np.array(out)


def summary(rows):
    out = {}
    for horizon, probes in zip(HORIZONS, np.sum(rows, axis=0), strict=True):
        result = {}
        for name, (norm, load, field, first, second) in zip(NAMES, probes, strict=True):
            def interval(score, variance):
                if not norm:
                    return None
                scale = np.sqrt(2*variance*np.log(2/meters.RISK))
                return (1+(score+np.array([-scale, 0., scale]))/norm).tolist()
            result[name] = dict(strength=float(norm), transfer=interval(load, first),
                                electric=interval(field, second))
        out[str(horizon)] = result
    return out
