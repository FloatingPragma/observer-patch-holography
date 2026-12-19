"""What can each home learn from every intermediate message in the first consent?"""

import json

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ..unison import observer
from . import consent_paths, order_rate
from .remote_trips import HERE


def relay_paths(info, book):
    """Report hops and possible locations of a change, indexed source then destination."""
    neighbors = np.asarray(info["neighbors"])
    graph = np.zeros((book.n, book.n), bool)
    graph[np.arange(book.n)[:, None], neighbors] = True
    if not np.array_equal(graph, graph.T):
        raise ValueError("nonreciprocal neighborhood")
    hops = shortest_path(graph, unweighted=True)
    if not np.isfinite(hops).all():
        raise ValueError("missing relay")
    reach = np.eye(book.n, dtype=bool)
    for a, b in book.pair:
        reach[:, a] = reach[:, b] = reach[:, a] | reach[:, b]
    return hops.astype(int), reach


def bounds(book, opening, hops, proofs):
    """Upper bound on each speaker's first report of each kind over ALL winners."""
    diameter = int(hops.max())
    cap = np.full((2, book.n), diameter+1)
    for j, sign, radius, surplus, bits in proofs:
        if sign not in (-1, 1) or not 0 <= j < book.n:
            raise ValueError("wrong relay")
        start, loss, sites = consent_paths.force_location(book, opening, 1, 1+sign, bits)
        distances = hops[:, sites].max(axis=1)
        if start-loss != surplus or distances[j] > radius:
            raise ValueError("unverified radius")
        i = (sign+1)//2
        cap[i] = np.minimum(cap[i], distances)
    if cap.max() > diameter:
        raise ValueError("missing kind")
    return cap


def first(row, hops):
    """Relay indices of the first vacancy and double at each speaker."""
    return np.array([hops[:, row == kind].min(axis=1) for kind in (0, 2)])


def certified(info, book, proofs):
    """Matrices indexed [listener, origin]. Ordinary channels are checked separately."""
    hops, reach = relay_paths(info, book)
    cap = bounds(book, info["initial_loads"], hops, proofs)
    # First radius at which any changed site could contribute to a speaker's word.
    near = np.column_stack([hops[:, sites].min(axis=1) for sites in reach])
    speakers = np.asarray(info["neighbors"])
    actual = first(np.asarray(book.ends[0]), hops)
    if np.any(actual > cap):
        raise ValueError("record exceeds the certificate")
    # At equality the two kinds are certain in both alternatives by the cut.
    # An actual witness alone needs strict separation from the changed region.
    uniform = (near >= cap.max(axis=0)[:, None])[speakers].all(axis=1)
    fixed = (near > actual.max(axis=0)[:, None])[speakers].all(axis=1)
    dist = order_rate.delays(info, book, True)
    return hops, dist.T, fixed, uniform


def reversals(info, book):
    """One row per odd split. Hold all other comparator choices fixed."""
    flips = np.flatnonzero([sum(e[:2]) % 2 for e in book.raw[:book.M]])
    stock = np.tile(info["initial_loads"], (len(flips), 1))
    for h, (a, b) in enumerate(book.pair):
        winner = book.raw[h][-1] ^ (flips == h)
        total = stock[:, a]+stock[:, b]
        stock[:, a] = (total+winner)//2
        stock[:, b] = total-stock[:, a]
    return flips, stock


def controls(info, book, hops, distance, protected):
    """Find a changed incoming word even when the last decision stays the same."""
    flips, stock = reversals(info, book)
    speakers = np.asarray(info["neighbors"])
    baseline = first(np.asarray(book.ends[0]), hops)
    changed = np.array([first(row, hops) for row in stock])
    heard = (changed != baseline).any(axis=1)[:, speakers].any(axis=2)
    a, b = np.asarray(book.pair)[flips].T
    if np.any((protected[:, a] | protected[:, b]).T & heard):
        raise ValueError("changed protected report")
    # The fresh choice belongs to both ends. Test separation from the closer one.
    margin = np.minimum(distance[:, a], distance[:, b]).T
    h, listener = np.unravel_index((heard*margin).argmax(), heard.shape)
    if not heard[h, listener]:
        raise ValueError("no response control")
    def trace(row):
        return np.minimum(row[:, speakers[listener]], hops.max())
    example = dict(seam=book.edge[flips[h]], ends=[int(a[h]), int(b[h])],
                   listener=int(listener), margin=int(margin[h, listener]),
                   speakers=speakers[listener].tolist(), before=trace(baseline).tolist(),
                   after=trace(changed[h]).tolist())
    return dict(flips=len(flips), changed=int(heard.sum()),
                beyond_two=int((heard & (margin > 2)).sum()), example=example)


def meter_bits(tape):
    """Opening common sign. Exchange and negate the copies on any chosen seam."""
    lo, hi = tape["lo"][0], tape["hi"][0]
    if (np.any(lo+hi == 0) or not np.array_equal(lo-hi, -hi-(-lo))
            or not np.array_equal(lo > hi, -hi > -lo)
            or not np.array_equal(lo+hi > 0, -hi-lo < 0)):
        raise ValueError("unresolved common sign")
    return lo+hi > 0


def compare_delivery(key, home, digest, bits):
    folder = HERE/"records"/key
    log = json.loads((folder/"home.json").read_bytes())
    with np.load(folder/"pass.npz") as tape, np.load(folder/"versions.npz") as book:
        _, data, _, receipt = observer.delivered(
            log, dict(tape), dict(book), home, corner_bundle=True)
    if not np.array_equal(meter_bits(data), bits):
        raise ValueError("different opening sums")
    if receipt["active_sha256"] != digest:
        raise ValueError("different active records")
    return receipt
