"""A change in one comparison, traced by the subsequent transaction words."""
from dataclasses import dataclass

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

from ...chime import sphere
from ...unison.candidate import appointments
from ...unison_loom import reader

STARTS = (3, 7, 11, 15)
HORIZON = 32


@dataclass(frozen=True)
class Trip:
    begin: int
    gate: int
    matched: int
    steps: int
    A: int
    B: int
    launch: int
    receive: int
    release: int
    back: int
    path: tuple

    def markers(self):
        return ((self.A, self.launch, self.back), (self.B, self.receive, self.release))


class Circuit:
    """Fixed appointments. A wire ends at the next contact of its own home."""

    def __init__(self, info):
        grid = reader.layout(info)
        visits, self.order, self.index, *_ = appointments(info)
        np.testing.assert_array_equal(grid.pair[self.index], self.order)
        self.n = grid.n
        self.ends = grid.pair[self.index].T
        self.slots = grid.slot[self.index].T
        self.flags = info['stop_flags']
        size = len(self.order)
        rank = np.full((grid.n, 3), -1)
        rank[self.ends, self.slots] = np.arange(size)
        if rank.min() < 0 or np.any(np.diff(rank, axis=1) <= 0):
            raise ValueError('inconsistent local appointment order')
        after = rank[self.ends, (self.slots+1) % 3]+size*(self.slots == 2)
        self.after = after.T.tolist()
        graph = csr_matrix((np.ones(size), tuple(self.ends)), shape=(grid.n, grid.n))
        self.distance = shortest_path(graph, directed=False, unweighted=True)
        self.orders = [sphere._layers(self.order, visits, rev) for rev in (False, True)]

    def trace(self, codes, bits, start, gate):
        """Return two sequences of address changes until reunion or censoring."""
        size = len(self.order)
        left = 1-2*bits[start][gate]
        changes = (left, -left)
        place = list(self.order[gate])
        paths = [[(start, site)] for site in place]
        pending = [start*size+k for k in self.after[gate]]
        limit = min(len(codes), start+HORIZON+1)*size
        while min(pending) < limit:
            if pending[0] == pending[1]:
                return pending[0]//size, paths
            side = int(pending[1] < pending[0])
            t, e = divmod(pending[side], size)
            word = codes[t][e]
            incoming = word//27+word//9 % 3+changes[side]
            delta = incoming//2+(incoming % 2)*bits[t][e]-word//3 % 3
            if (not 0 <= incoming <= 4 or delta not in (0, changes[side])
                    or place[side] not in self.order[e]):
                raise ValueError('broken unit difference')
            output = int(delta == 0)
            dest = self.order[e][output]
            if dest != place[side]:
                paths[side].append((t, dest))
                place[side] = dest
            pending[side] = t*size+self.after[e][output]
        return None

    def relay(self, paths):
        """First return. Require an isolated station with a complete close."""
        choices = []
        for j, path in enumerate(paths):
            other = {home for _, home in paths[1-j]}
            start, home = path[0]
            if home in other or len(path) < 3:
                continue
            launch = path[1][0]
            visited = {home}
            stations = []
            for k, (t, site) in enumerate(path[1:], 1):
                if site == home:
                    eligible = [s for s in stations if s[2] < t]
                    if t > start and eligible:
                        choices.append((max(eligible), home, t, j, launch))
                    break
                if k+1 == len(path):
                    break
                release = path[k+1][0]
                if site not in other | visited and launch < t < release:
                    stations.append((int(self.distance[home, site]), t, release, site))
                visited.add(site)
        if choices:
            return max(choices)

    def candidates(self, words, flips, *, only=None):
        codes = words[self.ends[0], :, self.slots[0]].T.tolist()
        bits = flips.tolist()
        for start in (STARTS if only is None else (only[0],)):
            if start < 0:
                raise ValueError('negative report label')
            if start+1 >= len(codes):
                continue
            for gate, word in enumerate(codes[start]):
                if only is not None and (start, gate) != only:
                    continue
                if (word//27 + word//9 % 3) % 2 == 0:
                    continue
                found = self.trace(codes, bits, start, gate)
                if found is None:
                    continue
                last, paths = found
                choice = self.relay(paths)
                if choice is None or choice[0][0] < 3:
                    continue
                (steps, enter, leave, station), home, back, side, launch = choice
                path = []
                old = home
                for t, site in paths[side][1:]:
                    path.append((t, old, site))
                    if site == home:
                        break
                    old = site
                yield Trip(start, gate, last, steps, home, station, launch,
                           enter, leave, back, tuple(path))

    def alternate(self, words, flips, trip):
        """Check both legal service orders. Keep the whole stopping record."""
        start, end = trip.begin, trip.matched
        bits = flips.copy()
        bits[start, trip.gate] ^= 1
        changed = words.copy()
        for k, layers in enumerate(self.orders):
            loads = words[:, start, 0]//27
            for t in range(start, end+1):
                step = sphere._pass(loads, layers, bits[t])
                if k and not np.array_equal(step, changed[:, t]):
                    raise ValueError('order-dependent transaction')
                changed[:, t] = step
                flags = int((loads == 0).any())+2*int((loads == 2).any())
                if flags != self.flags[t+1]:
                    return None
            np.testing.assert_array_equal(loads, words[:, end, 2]//3 % 3)
        delta = (changed[:, :, 2].astype(int)//3 % 3 -
                 words[:, :, 2].astype(int)//3 % 3)
        j = self.order[trip.gate].index(trip.A)
        sign = (1-2*j)*(1-2*int(flips[start, trip.gate]))
        if (delta[trip.A, trip.launch:trip.back].any()
                or np.any(delta[trip.B, trip.receive:trip.release] != sign)):
            raise ValueError('discrepancy on the wrong boundary')
        if delta[trip.A, trip.back] != sign:
            return None
        return changed, bits, delta

    def ranked(self, words, flips):
        return sorted(self.candidates(words, flips), key=lambda r: (-r.steps, r.begin, r.gate))

    def windows(self, words, flips, primary):
        """Use disjoint stations for hand forecasts conditional on all transfers."""
        trips = [primary] if isinstance(primary, Trip) else []
        used = {h for r in trips for h in (r.A, r.B)}
        for trip in self.ranked(words, flips):
            if used.intersection((trip.A, trip.B)):
                continue
            pair = self.alternate(words, flips, trip)
            if pair is None:
                continue
            # Test the same gate in isolation. Global selection is required
            # for the single randomized comparison, never for these signs.
            reverse = list(self.candidates(*pair[:2], only=(trip.begin, trip.gate)))
            if reverse != [trip]:
                raise ValueError('asymmetric local comparison')
            trips.append(trip)
            used.update((trip.A, trip.B))
        return trips

    def choose(self, words, flips):
        for trip in self.ranked(words, flips):
            pair = self.alternate(words, flips, trip)
            if pair is not None:
                return trip, pair

    def select(self, words, flips):
        """Use an involution on starts. Consult no electric sums or signs."""
        first = self.choose(words, flips)
        if first is None:
            return 'absent', None
        trip, (other, switched, delta) = first
        reverse = self.choose(other, switched)
        if reverse is None:
            return 'missing', None
        if reverse[0] != trip:
            return 'unstable', None
        restored, original, difference = reverse[1]
        np.testing.assert_array_equal(restored, words)
        np.testing.assert_array_equal(original, flips)
        np.testing.assert_array_equal(difference, -delta)
        return trip, delta


def inputs(info, contrast):
    circuit = Circuit(info)
    words = sphere._codes(info).reshape(circuit.n, -1, 3)
    if (contrast.shape != (words.shape[1], len(circuit.order))
            or not np.isfinite(contrast).all() or np.any(contrast == 0)):
        raise ValueError('incomplete comparator record')
    flips = (contrast[:, circuit.index] > 0).astype(np.uint8)
    return circuit, words, flips
