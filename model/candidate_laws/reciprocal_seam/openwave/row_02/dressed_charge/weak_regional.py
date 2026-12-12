"""Regional log weights, signed exchange and the missing two-contact observable."""

import cmath
from functools import cache
from hashlib import sha256
from itertools import combinations
import json
from math import cos, log, pi, sqrt

import numpy as np

from ....electric import CHARGE_THIRDS as Q, repair_terms, swap_term
from ..enclosure.transport.transfer.diamond import measure as diamond
from . import weak_coast as c
from . import weak_duration as d

SEED, STARTS = 1553776928, 2**60
SOURCE = "196e03eee84007a900925232a7143bbdfc2ef8567c440e3f291c75bfd251db79"
ring, sharp = diamond.ring, diamond.sharp
SLOTS = (6, 0, 1)
LEAVES = (1, 3, 5)
EYE = np.eye(3)


def word(i):
    labels = [4, 4, 0, 0, 0, 0, 4, 1, 4, 1, 4, 1]
    labels[i] = 5
    return tuple(labels)


WORDS = tuple(map(word, SLOTS))


def field(labels):
    """The same circulation convention for every origin and every read."""
    baseline = ring.stationary(0, LEAVES)
    shift = {6: 6, 1: 0}.get(next(j for j, k in enumerate(labels) if Q[k] == -3))
    values = tuple(g+3*(j == shift) for j, g in enumerate(baseline))
    if ring.t.tags(values) != tuple(Q[i] for i in labels):
        raise ValueError("Check all charge cuts")
    return values


def exchanged(labels, edge):
    i, j = sharp.EDGES[edge]
    term = swap_term(labels[i], labels[j])
    out = list(labels)
    out[i], out[j] = term.left, term.right
    if term.amplitude != 1:
        raise ValueError("Full exchange phase changed")
    return tuple(out), term.flux


def contact(edge):
    out = np.zeros((3, 3))
    for k, labels in enumerate(WORDS):
        final, flux = exchanged(labels, edge)
        if tuple(x+flux*(j == edge) for j, x in enumerate(field(labels))) != field(final):
            raise ValueError("Unreturned displacement")
        out[WORDS.index(final), k] = 1
    return out


@cache
def origins():
    data = sharp.OUTPUT.read_text(encoding="utf-8").encode()
    chart = json.loads(data)
    if (sha256(data).hexdigest() != SOURCE or chart["sites"] != ring.t.SITES
            or chart["manifest_sha256"] != sharp.native.MANIFEST
            or sharp.EDGES != ring.t.EDGES or any(7*p != 1 for p in sharp.prior())):
        raise ValueError("Check the enrolled contacts, order and home weights")
    order = diamond.schedule(chart["chart"])
    back = sharp.columns(None)
    homes = sorted(set().union(*(sharp.preimages(w, order, back, False) for w in WORDS)))
    return [(home, forward(home, order)) for home in homes]


def forward(home, order):
    """Sum amplitudes inside one collar record and probabilities across records."""
    paths = [(home, field(home), (), 1.)]
    for _, i, j, outside in order:
        branches = []
        for labels, electric, marks, amplitude in paths:
            if j is None:
                if abs((0, 1, 1, 1, 1, 1, 2)[labels[i]]-outside) == 2:
                    raise ValueError("Exterior split on a retained origin")
                branches.append((labels, electric, marks, amplitude))
                continue
            edge = sharp.EDGES.index((i, j))
            for term in repair_terms(labels[i], labels[j]):
                out = list(labels)
                out[i], out[j] = term.left, term.right
                e = list(electric)
                e[edge] += term.flux
                branches.append((tuple(out), tuple(e), marks+(term.collar,),
                                 amplitude*float(term.amplitude)))
        paths = branches
    vectors = {}
    for labels, electric, marks, amplitude in paths:
        if electric != field(labels):
            raise ArithmeticError("Origin and exchange give different dressings")
        vectors.setdefault(marks, np.zeros(3))[WORDS.index(labels)] += amplitude
    return sum(np.outer(v, v) for v in vectors.values())


def reference(weight=1):
    """Relative weight of vacancy and double versus each resolved single label."""
    total = sum(weight**(home.count(0)+home.count(6))*block for home, block in origins())
    return total/np.trace(total), float(np.trace(total))/(5+2*weight)**12


def instruments():
    ab, bc = contact(6), contact(0)
    ac = bc@ab@bc  # Reserve AB, BC, AB for the clock comparison.
    cycle = ab@bc
    uniform = (EYE+cycle+cycle.T)/3
    odd = (EYE-ac)/2
    return np.array([uniform, odd, EYE-uniform-odd])


def histogram(rng, n, p):
    p = np.asarray(p, float)
    if p.min() < -1e-13 or abs(sum(p)-1) > 1e-13:
        raise ValueError("Incomplete outcome bank")
    return rng.multinomial(n, p.clip(0, 1)/p.clip(0, 1).sum())


def spectral(rng, n, rho):
    counts = histogram(rng, n, [np.trace(p@rho) for p in instruments()])
    return counts.tolist()


def tomography(rng, n, sigma, eps):
    """Independent charge counts and two quadratures on every pair."""
    diagonal = histogram(rng, n, np.diag(sigma))
    estimate = np.diag(diagonal/n).astype(complex)
    records = [diagonal.tolist()]
    for i, j in combinations(range(3), 2):
        for phase in (1, -1j):
            rows = [(EYE[i]+s*phase*EYE[j])/sqrt(2) for s in (1, -1)]
            rows.append(EYE[3-i-j])
            counts = histogram(rng, n, [(v.conj()@sigma@v).real for v in rows])
            records.append(counts.tolist())
            estimate[i, j] += phase.conjugate()*(counts[0]-counts[1])/(2*n)
            estimate[j, i] = estimate[i, j].conjugate()
    lam, basis = np.linalg.eigh(estimate)
    eta = (1+2*sqrt(2))*eps
    if lam[0] <= eta:
        raise ArithmeticError("Unresolved smallest weight")
    score = -(basis*np.log(lam))@basis.conj().T
    return dict(records=records, endpoint=c.interval(2*score[0, 2].real, 2*eta/(lam[0]-eta)))


def probabilities(counts, eps):
    return [c.interval(x/sum(counts), eps) for x in counts]


def ratio_log(a, b):
    return [log(x) for x in c.ratio(a, b)]


def probe(sign):
    # A balanced routed exchange and a charge-conditioned phase at C.
    x = (EYE[0]+sign*EYE[2])/sqrt(2)
    return np.outer(x, x)


def spectator(rng):
    # Leaf 5 to seat 0 via seat 5. Neither end position A or C participates.
    z = []
    for labels in (WORDS[0], WORDS[2]):
        w = [0]*12
        out = labels
        for edge in (11, 5, 11):
            out, change = exchanged(out, edge)
            w[edge] += change
        if w != [0]*5+[-1]+[0]*5+[1] or out[5] != labels[5]:
            raise ArithmeticError("Check spectator path")
        late, early = [(tuple(w), 2)], [(tuple(w), 1)]
        angle = ring.t.phase.phase_kappa(ring.CHART, field(labels), late, early)/18
        visibility = ring.GROUND.visibility(ring.CHART, late, early, 18)
        z.append(visibility*cmath.exp(1j*float(angle)))
    results = {}
    for key, value in zip(("A", "C", "plus", "minus"), z+[sum(z)/2]*2, strict=True):
        clicks = [int(rng.binomial(d.TRIALS, (1+x)/2)) for x in (value.real, -value.imag)]
        reading = 2*complex(clicks[0], -clicks[1])/d.TRIALS-complex(1, -1)
        results[key] = dict(clicks=clicks, angle=c.interval(*d.quadrant(reading, 2*sqrt(2)*d.RADIUS)))
    return results


def two_positions(rng, matrix, marked):
    """Two independent phase checks on the routed transposition."""
    records = []
    for left, right in ((0, 2), (2, 0)):
        ket = (EYE[left]+EYE[1])/sqrt(2)
        rho = np.outer(ket, ket)
        if marked:
            rho = np.diag(np.diag(rho))
        out = matrix@rho@matrix.T
        axes = []
        for phase in (1, -1j):
            vectors = [(EYE[1]+s*phase*EYE[right])/sqrt(2) for s in (1, -1)]+[EYE[left]]
            p = [(v.conj()@out@v).real for v in vectors]
            axes.append(histogram(rng, d.TRIALS, p).tolist())
        records.append(axes)
    return records


def route(rng):
    """B counts each of the three contacts on its material hand."""
    hands = {k: d.hand(rng, k) for k in (0, 1, 6, 12, 18)}
    idle, one = hands[0], hands[1]
    t = one["angle"]-idle["angle"]
    dt = one["error"]+idle["error"]
    if not dt < t < pi-dt:
        raise ArithmeticError("Unresolved unit pulse")
    for k, hand in hands.items():
        raw = hand["angle"]-idle["angle"]
        value = raw+2*pi*round((k*t-raw)/(2*pi))
        err = hand["error"]+idle["error"]
        if abs(value-k*t)+err+k*dt >= pi:
            raise ArithmeticError("Unresolved winding")
        hand["duration"] = c.interval(value/d.GAP, err/d.GAP)
    exits = []
    matrix = EYE
    for edge in (6, 0, 6):
        matrix = contact(edge)@matrix
        exits.append([histogram(rng, d.TRIALS, row**2).tolist() for row in matrix.T])
    return dict(hands=hands, exits=exits, records=two_positions(rng, matrix, False),
                marked=two_positions(rng, matrix, True))


def assess(rng, weight, hands):
    sigma, chance = reference(weight)
    # Separate draws for the seven tomography settings and the spectrum.
    counts = [int(rng.binomial(STARTS, chance)) for _ in range(8)]
    n = min(counts)
    if n == 0:
        raise ArithmeticError("No complete reference bank")
    eps = sqrt(log(8192/.01)/(2*n))+1e-10
    direct = tomography(rng, n, sigma, eps)
    spectrum = spectral(rng, n, sigma)
    p = probabilities(spectrum, eps)
    gap, high = (ratio_log(a, p[0]) for a in p[1:])
    ratio = c.ratio(high, gap)
    half = c.ratio([pi, pi], gap)
    duration = hands[18]["duration"]
    score, records = [], []
    for sign in (1, -1):
        outcomes = spectral(rng, d.TRIALS, probe(sign))
        records.append(outcomes)
        _, a, b = probabilities(outcomes, d.RADIUS)
        score.append(c.combine((-1, c.product(gap, a)), (-1, c.product(high, b))))
    delta = c.combine((1, score[0]), (-1, score[1]))
    phase = c.combine((pi, ratio))
    angle = sum(phase)/2
    bound = 4/9*(phase[1]-phase[0])/2
    predicted = c.interval(5/9+4/9*cos(angle), bound)
    first = c.product(phase, c.ratio(hands[6]["duration"], duration))
    predicted_first = c.interval(2/9*(1-cos(sum(first)/2)), (first[1]-first[0])/9)
    return dict(weight=weight, chance=chance, accepted=counts, used=n,
                direct=direct, spectrum=spectrum, gaps=[gap, high], probes=records, delta=delta,
                modular_half=half, modular_per_hand=c.ratio(half, duration), ratio=ratio,
                predicted_B=[max(0, predicted[0]), min(1, predicted[1])],
                predicted_first_A=predicted_first)


def run():
    rng = np.random.default_rng(SEED)
    route_data = route(rng)
    return dict(seed=SEED, starts=STARTS, trials=d.TRIALS, source_sha256=SOURCE,
                release=sharp.native.RELEASE, archive_run=sharp.native.RUN,
                sites=ring.t.SITES, manifest_sha256=sharp.native.MANIFEST,
                route=route_data, spectator=spectator(rng),
                ordinary=assess(rng, 1, route_data["hands"]),
                biased=assess(rng, 2, route_data["hands"]))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
