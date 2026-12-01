"""Read a static ternary source from charged-port reports on a single legal cell."""
from functools import lru_cache
from fractions import Fraction
from math import ceil
from numbers import Integral

from mpmath import iv
import numpy as np
import sympy as sp
from scipy.special import xlogy

from . import face_probe as probe, frames, law


TRIALS = 2048


@lru_cache(maxsize=1)
def geometry():
    incidence = np.zeros((len(law.faces()), law.PORTS), dtype=int)
    for i, face in enumerate(law.faces()):
        incidence[i, list(face)] = 1
    pivots, rows = {}, []
    for i, row in enumerate(incidence):
        x = row.copy()
        for col in sorted(pivots):
            if x[col]:
                x ^= pivots[col]
        if x.any():
            pivots[int(np.flatnonzero(x)[0])] = x
            rows.append(i)
    if len(rows) != law.PORTS:
        raise ArithmeticError('the faces cannot resolve all source parities')
    minor = sp.Matrix(incidence[rows])
    adj, det = minor.adjugate(), int(minor.det())
    inv_mod4 = np.array((pow(det, -1, 4) * adj) % 4, dtype=int)
    if not np.array_equal((incidence[rows] @ inv_mod4) % 4, np.eye(law.PORTS)):
        raise ArithmeticError('invalid modular face inverse')
    return incidence, tuple(rows), inv_mod4, np.array(adj, dtype=int), det


@lru_cache(maxsize=None)
def instrument(word, turns):
    faces = tuple(law.faces()[i] for i in word)
    active, bypass, path = probe.itinerary(faces, turns)
    # Check the emitted path against the requested fluxes, including all
    # connecting transfers. Opposite traversals of a seam cancel exactly.
    edges = {edge: i for i, edge in enumerate(law.CELL_SEAMS)}
    def chain(walk):
        counts = np.zeros(len(edges), dtype=int)
        for u, v in zip(walk, walk[1:]):
            counts[edges[min(u, v), max(u, v)]] += 1 if u < v else -1
        return counts
    winding = sum((chain(f + f[:1]) for f in faces))
    if (path[0] != active or path[-1] != active or bypass in path
            or not np.array_equal(chain(path), turns*winding)):
        raise ArithmeticError('the emitted probe path measures a different winding')
    return active, bypass, path


def _bits(ports, word, turns):
    active, bypass, _ = instrument(word, turns)
    if not np.issubdtype(ports.dtype, np.integer) or not np.all((ports == active) | (ports == bypass)):
        raise ValueError('recorded port outside this instrument')
    return (ports == active).astype(int)


def _second_queries(parity):
    rows = geometry()[1]
    pivot = next((i for i, bit in enumerate(parity) if bit), None)
    for j, bit in enumerate(parity):
        if j != pivot:
            yield j, (rows[pivot], rows[j]) if bit else (rows[j],)


def _classify_common_prefix(records):
    """Return a candidate and an acceptance bit per transcript with the same first twelve ports."""
    _, rows, inverse, _, _ = geometry()
    if records.ndim != 2 or not len(records) or records.shape[1] < len(rows):
        raise ValueError('incomplete charged port transcript')
    prefix = records[:, :len(rows)]
    if not np.all(prefix == prefix[0]):
        raise ValueError('batch must have a common first round')
    parity = [int(_bits(prefix[0, j], (f,), 10)) for j, f in enumerate(rows)]
    queries = list(_second_queries(parity))
    if records.shape[1] != len(rows) + len(queries):
        raise ValueError('wrong transcript length for these parity reports')
    residues = np.ones((len(records), len(rows)), dtype=int)
    for k, (j, word) in enumerate(queries, len(rows)):
        residues[:, j] = 2 * _bits(records[:, k], word, 5) - parity[j]
    # Odd pivot is represented by +1. Simultaneous sign reversal of all
    # residues gives the same reports. Each face has the offset 30 = 2 mod 4.
    loads = ((residues - 2) @ inverse.T) % 4
    other = (-loads) % 4
    def legal(x):
        return (x.max(axis=1) <= 2) & (x.sum(axis=1) % law.PORTS == 0)
    keep, flip = legal(loads), legal(other)
    unique = (keep | flip) & ~(keep & flip & (loads != other).any(axis=1))
    return np.where(keep[:, None], loads, other), unique


def _decode_common_prefix(records):
    loads, valid = _classify_common_prefix(records)
    if not valid.all():
        raise ValueError('port transcript has no unique legal registered source')
    return loads


def decode_ports(records):
    """Decode the ordered physical port IDs of the adaptive −3 experiment."""
    return _decode_common_prefix(_integers(records)[None, :])[0]


def _integers(values):
    values = tuple(values)
    if any(not isinstance(n, Integral) or isinstance(n, (bool, np.bool_)) for n in values):
        raise ValueError('expected integer instrument values')
    # Mixing numpy unsigned port IDs with signed IDs can promote them to floats.
    return np.asarray([int(n) for n in values])


def acquire_ports(read):
    """Request a fresh bypass probe for each (active, bypass, path) setting and retain its physical port."""
    rows = geometry()[1]
    reports = [read(*instrument((f,), 10)) for f in rows]
    parity = [int(_bits(np.asarray(port), (f,), 10)) for port, f in zip(reports, rows, strict=True)]
    for _, word in _second_queries(parity):
        reports.append(read(*instrument(word, 5)))
    return tuple(reports)


def native_transcript(loads):
    """Run the adaptive schedule with native seam pulses on a sharp registered placement."""
    loads = _integers(loads)
    if (loads.shape != (law.PORTS,) or not np.issubdtype(loads.dtype, np.integer)
            or loads.min() < 0 or loads.max() > 2 or loads.sum() % law.PORTS):
        raise ValueError('expected a legal ternary source on one cell')
    species = law.B
    cost = law.framed_cell_cost(species, loads)
    eye = np.eye(law.PORTS)

    def read(active, bypass, path):
        state = probe.port_pulse(species, cost, active, bypass, 3)[:, bypass]
        state = probe.path_operator(species, cost, path) @ state
        outcome = abs(probe.port_pulse(species, cost, active, bypass, 9) @ state)**2
        port = int(np.argmax(outcome))
        probe.check(outcome, eye[port], 'native acquisition is not a deterministic port reading')
        return port

    return acquire_ports(read)


def _legal_grid():
    code = np.arange(3**law.PORTS, dtype=np.int32)
    grid = ((code[:, None] // (3**np.arange(law.PORTS))) % 3).astype(np.int8)
    return grid[grid.sum(axis=1) % law.PORTS == 0]


def _holonomies(species, grid):
    """From the native hopping elements, independently of the face-sum decoder."""
    result = np.empty((len(grid), len(law.faces())), dtype=complex)
    left, right = np.array(law.CELL_SEAMS).T
    for start in range(0, len(grid), 1024):
        batch = grid[start:start+1024]
        # frames.costs uses the total-twelve field. Both uniform extrema use
        # the native single-placement entry point with their actual totals.
        costs = frames.costs(species, batch)
        for j in np.flatnonzero(batch.sum(axis=1) != law.PORTS):
            costs[j] = law.framed_cell_cost(species, batch[j])
        forward = -2 * costs[:, right, left]
        backward = -2 * costs[:, left, right]
        probe.check(abs(forward), 1, 'a charged link changes the norm')
        probe.check(backward, forward.conj(), 'a retraced connector changes the phase')
        for i, (a, b, c) in enumerate(law.faces()):
            result[start:start+len(batch), i] = -8 * costs[:, b, a]*costs[:, c, b]*costs[:, a, c]
    return result


def _sharp_ports(phases, word, turns):
    active, bypass, _ = instrument(word, turns)
    amplitude = phases[:, word].prod(axis=1)**turns
    # Split the probe at the same link used for recombination. Its phase
    # cancels, including when that link is controlled by an unknown source.
    both = abs(np.column_stack((1+amplitude, 1-amplitude)))**2 / 4
    bit = np.argmax(both, axis=1)
    probe.check(both, np.eye(2)[bit], 'query has a nondeterministic or lost outcome')
    return np.where(bit, active, bypass)


@lru_cache(maxsize=None)
def count_lookup(species):
    """Maximum likelihood face sum for every possible active-port count."""
    if species not in law.FRAMED:
        raise ValueError('a charged probe is required')
    p = (1 - np.cos(2*np.pi*species.load*(np.arange(7)+30)/60))/2
    p[0] = 0 if species.load % 2 == 0 else 1
    counts = np.arange(TRIALS+1)[:,None]
    scores = xlogy(counts,p) + xlogy(TRIALS-counts,1-p)
    return scores.argmax(axis=1), p


def _count_error_ppb(species):
    """Certify the actual integer decision regions against outward bounds on their binomial tails."""
    lookup, probabilities = count_lookup(species)
    scale = 10**12
    errors = []
    for s, p in enumerate(probabilities):
        counts = np.flatnonzero(lookup == s)
        if not len(counts) or not np.all(np.diff(counts) == 1):
            raise ArithmeticError('the face-sum classifier has an empty or disconnected count interval')
        winding = species.load * (s + 30) % 60
        if winding in (0, 30):
            exact = TRIALS * int(winding == 30)
            if lookup[exact] != s:
                raise ArithmeticError('classifier lost a deterministic count')
            errors.append(Fraction(0))
            continue
        center = round(p*scale)
        lo, hi = Fraction(center-2, scale), Fraction(center+2, scale)
        interval = (1-iv.cos(2*iv.pi*winding/60))/2
        if not (iv.mpf(center-2)/scale <= interval and interval <= iv.mpf(center+2)/scale):
            raise ArithmeticError('the rational enclosure misses a detector probability')
        error = Fraction(0)
        for k, endpoint, left in ((int(counts[0])-1, lo, True), (int(counts[-1])+1, hi, False)):
            if not 0 <= k <= TRIALS:
                continue
            if (k < TRIALS*endpoint) != left or k == TRIALS*endpoint:
                raise ArithmeticError('count threshold does not lie in the claimed tail')
            # Optimized exponential Markov bound at k/N. At k=0,N this
            # equals the exact endpoint probability. Use the adverse endpoint.
            term = (endpoint*TRIALS/k)**k if k else Fraction(1)
            if k < TRIALS:
                term *= ((1-endpoint)*TRIALS/(TRIALS-k))**(TRIALS-k)
            error += term
        errors.append(error)
    bound = ceil(10**9 * len(law.faces()) * max(errors))
    if bound > 10**7:
        raise ArithmeticError('the whole-placement count error exceeds one percent')
    return bound


def decode_counts(species, active_counts):
    """One-circuit instrument with TRIALS fresh preparations per face. Reject inconsistent counts."""
    counts = _integers(active_counts)
    incidence, rows, _, adj, det = geometry()
    if (counts.shape != (len(incidence),) or not np.issubdtype(counts.dtype, np.integer)
            or counts.min() < 0 or counts.max() > TRIALS):
        raise ValueError('expected one bounded integer count per face')
    sums = count_lookup(species)[0][counts]
    numerators = adj @ sums[list(rows)]
    loads = numerators // det
    if (np.any(numerators % det) or loads.min() < 0 or loads.max() > 2
            or loads.sum() % law.PORTS or not np.array_equal(incidence @ loads, sums)):
        raise ValueError('decoded face sums are incompatible with any legal placement')
    return loads


def run():
    grid = _legal_grid()
    incidence, rows, _, _, _ = geometry()
    sums = grid @ incidence.T
    out = {'legal_placements':len(grid), 'faces_used_for_adaptive_read':list(rows)}
    for species in law.FRAMED:
        phases = _holonomies(species, grid)
        probe.check(phases, np.exp(2j*np.pi*species.load*(sums+30)/60), 'native Wilson loop mismatch')
        lookup, p = count_lookup(species)
        probe.check(abs(1-phases)**2/4, p[sums], 'single-circuit probabilities miss actual face totals')
        if not np.array_equal(lookup[np.rint(TRIALS*p).astype(int)], np.arange(7)):
            raise ArithmeticError('mean counts failed to return all seven face sums')
        out[species.name] = {'single_face_active_probabilities':p.round(10).tolist(),
                             'trials_per_face':TRIALS, 'whole_placement_error_ppb':_count_error_ppb(species)}
        if species == law.B:
            def read(word, turns):
                return _sharp_ports(phases, word, turns)
            first = np.column_stack([read((f,),10) for f in rows])
            patterns, groups = np.unique(first, axis=0, return_inverse=True)
            order = np.argsort(groups, kind='stable')
            groups_by_pattern = np.split(order, np.flatnonzero(np.diff(groups[order]))+1)
            resources = {}
            for pattern, idx in zip(patterns, groups_by_pattern, strict=True):
                parity = [int(_bits(port, (f,),10)) for port,f in zip(pattern,rows,strict=True)]
                queries = list(_second_queries(parity))
                second = [_sharp_ports(phases[idx],word,5) for _,word in queries]
                reports = np.column_stack((first[idx], *second))
                if not np.array_equal(_decode_common_prefix(reports), grid[idx]):
                    raise ArithmeticError('charged port records decoded a different registered placement')
                schedule = [((f,),10) for f in rows] + [(word,5) for _,word in queries]
                shots = len(schedule)
                pulses = sum(1+len(instrument(word,r)[2]) for word,r in schedule)
                resources.setdefault(shots, []).append((pulses,len(idx)))
            out['exact_reader'] = {str(k):{'placements':sum(n for _,n in entries),
                                            'pulse_range':[min(p for p,_ in entries), max(p for p,_ in entries)]}
                                   for k,entries in resources.items()}
    for loads in (grid[0], grid[-1], *probe.fixture()[0], np.ones(law.PORTS, dtype=int)):
        if not np.array_equal(decode_ports(native_transcript(loads)), loads):
            raise ArithmeticError('full native pulse history decodes to the wrong placement')
    return out
