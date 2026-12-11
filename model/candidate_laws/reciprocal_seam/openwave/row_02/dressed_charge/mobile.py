"""Full-contact release of a compact weak charge and its mobile compensators."""

import argparse
from collections import deque
from fractions import Fraction as F
from itertools import product
from math import asin, atan2, cos, expm1, factorial, log, pi, sin, sqrt

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import shortest_path
from scipy.sparse.linalg import splu

from ....electric import CHARGE_THIRDS, swap_term
from .fork import source
from .screening import resistance_interval

ROOT = 483
CHAIN = (481, 290, 291, 288)
BRANCH = (480, *CHAIN)
X = (sqrt(105) - 3)/12
GAIN = 1/(18*X)
REMOTE = (2901, 2906, 2942)
UPPERS = (2929, 2930)
DELAYS = (1, 54, 108)
TRIALS = 32768
SEED = 726_732
TOLERANCE = 5e-11


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def contacts():
    wiring, pairs = source()
    peers, active = wiring["peers"], wiring["enrolled"]
    adj = [sorted(map(int, row[used])) for row, used in zip(peers, active, strict=True)]
    require(len(adj) == 5120 and max(map(len, adj)) == 3, "different enrollment")
    require(adj[ROOT] == [480, 481, 482] and adj[480] == [ROOT], "short arm")
    trail = (ROOT, *CHAIN)
    for k in range(1, len(trail)):
        require(adj[trail[k]] == sorted(trail[k-1:k] + trail[k+1:k+2]), "long arm")
    require(adj[726] == [681, 727, 732], "wrong exterior")
    centers = (*[c for c, _, _ in pairs], ROOT)
    arms = (*[(a, b) for _, a, b in pairs], BRANCH)
    for root, arm in zip(centers, arms, strict=True):
        require(all(set(adj[a]) <= {root, *arm} for a in arm), "external leak")
    require(len({*centers, *sum(arms, ())}) == 15, "overlap")
    return adj, centers, arms


def incidence(adj):
    edges = [(i, j) for i, row in enumerate(adj) for j in row if i < j]
    require(len(edges) == 6789, "incomplete graph")
    d = sparse.csr_matrix(
        (np.tile([1, -1], len(edges)), (np.array(edges).ravel(), np.repeat(np.arange(len(edges)), 2))),
        shape=(len(adj), len(edges)),
    )
    return d, edges


def columns(adj, centers, arms, stocks):
    """Apply the full generator to every input word, keeping outward amplitudes."""
    d, edges = incidence(adj)
    words = list(product(*arms))
    charges = np.array([CHARGE_THIRDS[i] for i in stocks])
    require(len(words) == 40 and sum(charges) == 0, "inventory")
    images = [*words]
    entries = []
    expected = []
    for k, word in enumerate(words):
        cost = 0
        for i, site in enumerate(word):
            depth = CHAIN.index(site)+1 if site in CHAIN else 1
            cost += depth * int(charges[i])**2
            # Every other contact exchanges two vacancies and contributes zero.
            for other in adj[site]:
                require(other not in word, "contact between occupied sites")
                term = swap_term(stocks[i], 0)
                require(term.flux == -charges[i] and term.right == stocks[i], "wrong current")
                dest = (*word[:i], other, *word[i+1:])
                if dest not in images:
                    images.append(dest)
                entries.append((k, images.index(dest)))
        expected.append(cost)
    lap = np.zeros((len(images), len(words)))
    for k, j in entries:
        lap[k, k] += 1
        lap[j, k] -= 1
    require(len(images) == 108, "leakage columns")

    # Independent longitudinal solve on the full enrollment, including the exterior.
    keep = np.array([k for k, row in enumerate(adj) if row and k != 0])
    rows = d[keep].astype(float)
    q = np.zeros((len(adj), len(words)+1))
    for k, word in enumerate([centers, *words]):
        q[list(word), k] = charges
    flow = rows.T @ splu((rows @ rows.T).tocsc()).solve(q[keep])
    np.testing.assert_allclose(d @ flow, q, atol=1e-10)
    norm = (flow**2).sum(axis=0)
    np.testing.assert_allclose(norm[1:] - norm[0], expected, atol=1e-9, rtol=0)
    sink = int(np.argmin(charges))
    terminals = [centers[sink], *(c for k, c in enumerate(centers) if k != sink)]
    lo, hi = resistance_interval(edges, terminals)
    require(float(lo)-1e-10 <= norm[0]/36 <= float(hi)+1e-10, "terminal field")
    return lap, np.array(expected)/36, (lo, hi)


def profile():
    split = np.array([-1, 1, 1, X, 1/3])
    odd = np.array([1, -1])
    return np.kron(np.kron(np.kron(odd, odd), odd), split)/sqrt(8*(split @ split))


def comparison(lap, potential, gain, records):
    """Mean above the parked configuration and full-state return failure bounds."""
    v = profile()
    n = len(v)
    h = gain*lap/2
    h[:n] += np.diag(potential)
    hv = h @ v
    # The first image has no amplitude at any centre, even for the controls.
    np.testing.assert_allclose(hv[n:], 0, atol=1e-13)
    mean = v @ hv[:n]
    h[:n] -= mean*np.eye(n)
    delta = h @ v
    second = h @ delta[:n]
    variance, fourth = delta @ delta, second @ second
    t = records/3
    high = variance*t*t
    low = high - t**4*(2*fourth + 6*variance**2)/24
    return float(mean), float(variance), float(max(0, low)), float(min(1, high))


def route(adj, start, end, occupied):
    """Bring a neutral stock to a remote vacancy without displacing any other stock."""
    previous = {start: None}
    todo = deque([start])
    while todo and end not in previous:
        a = todo.popleft()
        for b in adj[a]:
            if b not in occupied and b not in previous:
                todo.append(b)
                previous[b] = a
    require(end in previous, "blocked neutral route")
    path = [end]
    while path[-1] != start:
        path.append(previous[path[-1]])
    return tuple(reversed(path))


def strict_release(adj, records=54, gain=F(1)):
    """Herald U at 726 and L at 732. Move both uppers out before releasing."""
    stocks = {726: 4, 727: 4, 732: 5, **dict(zip(REMOTE, (1, 2, 3), strict=True))}
    lengths = []
    for start, end in zip((726, 727), UPPERS, strict=True):
        path = route(adj, start, end, stocks)
        lengths.append(len(path)-1)
        for a, b in zip(path[:-1], path[1:], strict=True):
            term = swap_term(stocks.pop(a), stocks.get(b, 0))
            require((term.left, term.right, term.flux) == (0, 4, 0), "neutral transport")
            stocks[b] = term.right
    require(stocks.pop(732) == 5 and not {726, 727}.intersection(stocks), "lower source")
    d, _ = incidence(adj)
    graph = abs(d) @ abs(d.T)
    distance = shortest_path(graph, directed=False, unweighted=True, indices=681)
    hops = int(min(distance[site] for site in stocks))
    require(hops == 87 and lengths == [89, 90], "changed buffer")
    # Integrate the occupation-amplitude tail at the exterior neighbour.
    x = F(records, 2)*F(gain)
    require(0 < x < hops+2 and 0 < gain <= 1, "unresolved tail")
    tail = x**(hops+1) / factorial(hops+1) / (1-x/(hops+2))
    weighted = sqrt(len(stocks)/8)*3.**(-hops)*expm1(2*float(gain)*records/3)
    error = min(sqrt(2)/3 * float(tail), weighted)
    phase = records/3*(float(gain)/2 + 1/4)
    return error, ((1+cos(phase))/2, (1+sin(phase))/2)


def interval(counts):
    """Unwrap the two measured hands without access to the release gain."""
    data = np.asarray(counts)
    require(data.shape == (len(DELAYS), 2) and np.issubdtype(data.dtype, np.integer)
            and data.min() >= 0 and data.max() <= TRIALS, "invalid count bank")
    delta = asin(2*sqrt(2)*(sqrt(log(2400)/(2*TRIALS)) + TOLERANCE))
    low, high = -1.5*pi, 1.5*pi
    phase, previous = 0., 1
    for (x, y), delay in zip(2*data.astype(float)/TRIALS - 1, DELAYS, strict=True):
        require(abs(np.hypot(x, y)-1) <= sin(delta), "lost phase coherence")
        observed = atan2(y, x)
        ratio = delay/previous
        require((1 + ratio)*delta < pi, "ambiguous clock transfer")
        phase = observed + 2*pi*round((ratio*phase - observed)/(2*pi))
        low, high = max(low, 3*(phase-delta)/delay), min(high, 3*(phase+delta)/delay)
        require(low <= high, "inconsistent clock readings")
        previous = delay
    return low, high


def simulated_counts(adj):
    """Sample the auxiliary forecast. The norm bounds limit the true-arm bias."""
    rng = np.random.default_rng(SEED)
    for gain in (F(1), F(1, 2)):
        bank = [strict_release(adj, n, gain) for n in DELAYS]
        errors, hands = zip(*bank, strict=True)
        require(max(errors) <= TOLERANCE, "unresolved exterior")
        counts = rng.binomial(TRIALS, hands)
        yield gain, counts, interval(counts)


def even_trial(gain):
    """Upper bound on a lower line by an even mode at the first fork."""
    hop = gain/2
    return np.linalg.eigvalsh([[hop+1/4, -sqrt(2)*hop], [-sqrt(2)*hop, 3*hop]])[0]


def report():
    adj, centers, arms = contacts()
    lap, potential, parked = columns(adj, centers, arms, (5, 1, 2, 3))
    mean, variance, _, _ = comparison(lap, potential, GAIN, 13)
    require(variance < 1e-24 and abs(mean-2*GAIN-1/3) < 1e-12, "compact line")
    print("Gain", GAIN, "parked", tuple(map(float, parked)))
    print("Total increment", mean, "lower increment", GAIN/2+1/4)
    print("Even trial", float(even_trial(GAIN)))
    print("Unit gain, 13 records", comparison(lap, potential, 1, 13))
    lap, potential, _ = columns(adj, centers, arms, (1, 2, 3, 5))
    print("Lower on split, 15 records", comparison(lap, potential, GAIN, 15))
    for gain, counts, recovered in simulated_counts(adj):
        for n in DELAYS:
            print("Strict arm", gain, n, "error and two hands", strict_release(adj, n, gain))
        print("Auxiliary counts", counts.tolist(), "joint interval", recovered)


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    report()
