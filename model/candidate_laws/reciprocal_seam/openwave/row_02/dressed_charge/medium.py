"""Stationary charge addition and removal from a common half-filled reference."""

from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations
from math import asin, comb, log, pi, sin, sqrt

import numpy as np
from scipy import sparse
from scipy.linalg import eigh

from .phase_consistency import doubled_errors
from . import medium_source
from .field import H

WORDS = {(m, sign): word for m, words in medium_source.WORDS.items()
         for sign, word in zip((1, -1), words, strict=True)}
DURATION, REPEATS = 512, 4
DELAYS = np.array([0] + [2**k for k in range(18)])
N = 2**15
PANELS = 2*len(DELAYS)*len(WORDS)*2  # two loaded gains
TAIL = 1e-8  # slack on the numerical energy differences used for tuning
CONNECTOR = 9/36


@dataclass
class Arm:
    words: np.ndarray
    cuts: np.ndarray
    swaps: np.ndarray
    matrix: sparse.csr_matrix

    def position(self, word):
        row, = np.flatnonzero((self.words == word).all(axis=1))
        return int(row)

    def contacts(self, ground):
        """Return the two independently sampled panels on internal links only."""
        weights = abs(ground)**2
        flux = weights@(self.cuts**2)
        odd = np.sum(abs(ground[:, None]-ground[self.swaps])**2, axis=0)/4
        return flux, odd


def build(m, shift, gain=1., start=1, far=0):
    """Binary occupancy on one arm. The first owner is at the connector."""
    k = m//2+shift
    if m % 2 or not (0 <= k <= m) or gain <= 0 or start not in (1, 2):
        raise ValueError("Check even arm length, charge sector, gain and colour pattern.")
    words = np.zeros((comb(m, k), m), int)
    for row, sites in zip(words, combinations(range(m), k), strict=True):
        row[list(sites)] = 1
    charge = [start, 3-start]*(m//2) - 3*words
    cuts = 3*far-np.cumsum(charge[:, :0:-1], axis=1)[:, ::-1]
    # The cuts point away from the contact. Unlike bits exchange exactly
    # one charge and write the corresponding change on that cut alone.
    code = words @ (1 << np.arange(m))
    order = np.argsort(code)
    changed = np.abs(np.diff(words, axis=1))
    targets = code[:, None] ^ (changed * (3 << np.arange(m-1)))
    swaps = order[np.searchsorted(code[order], targets)]
    np.testing.assert_array_equal(code[swaps], targets)
    i, j = np.nonzero(changed)
    moved = cuts[swaps[i, j]]-cuts[i]
    np.testing.assert_array_equal(moved[np.arange(len(i)), j], 3*(words[i, j]-words[i, j+1]))
    if np.count_nonzero(moved) != len(i):
        raise ValueError("A swap disturbed another cut.")
    diag = np.sum(cuts**2, axis=1)/36+gain*changed.sum(axis=1)/2
    exchange = sparse.csr_matrix((np.full(len(i), -gain/2), (i, swaps[i, j])),
                                 shape=(len(words), len(words)))
    matrix = sparse.diags(diag)+exchange
    if (matrix-matrix.T).nnz:
        raise ValueError("Unpaired exchange.")
    return Arm(words, cuts, swaps, matrix)


@dataclass
class Line:
    arm: Arm
    energies: np.ndarray
    modes: np.ndarray

    @property
    def energy(self):
        return float(self.energies[0])

    @property
    def ground(self):
        return self.modes[:, 0]

    def project(self, word):
        i = self.arm.position(word)
        weight = self.ground[i]**2
        # The coherent register encodes the difference from parking the
        # sharp input at its measured electric cost, before the free duration.
        parked = (self.arm.cuts[i]**2).sum()/36
        detuning = self.energies-self.energy
        x = H*detuning/2
        train = (np.sinc(DURATION*x/pi)/np.sinc(x/pi)
                 * np.exp(-1j*(DURATION-1)*x))**REPEATS
        projected = (train*self.modes[i, :])*np.exp(-1j*H*(DURATION-1)*REPEATS*parked)
        gap = min(detuning[1], 2*pi/H-detuning[-1])-TAIL
        if gap <= 0:
            raise ValueError("One arm admits an unresolved clock alias.")
        side = min(1., 1/(DURATION*sin(H*gap/2)))**(2*REPEATS)
        signal = np.sinc(DURATION*H*TAIL/(2*pi))**(2*REPEATS)
        if side > 1e-6*weight*signal:
            raise ValueError("The charged herald is unresolved.")
        return projected, float(weight*signal), float(side)


@lru_cache(maxsize=8)
def line(m, shift, gain):
    a = build(m, shift, gain)
    # Check conjugation against the independently constructed second arm.
    b = build(m, -shift, gain, start=2)
    np.testing.assert_array_equal(a.words, 1-b.words[::-1])
    np.testing.assert_array_equal(a.cuts, -b.cuts[::-1])
    if (a.matrix-b.matrix[::-1, ::-1]).nnz:
        raise ValueError("The two arm generators are not conjugate.")
    values, vectors = eigh(a.matrix.toarray(), driver="evd")
    defect = np.linalg.norm(a.matrix @ vectors - vectors*values)
    gram = np.linalg.norm(vectors.T @ vectors-np.eye(len(values)))
    if defect > 1e-10 or gram > 1e-10:
        raise ArithmeticError("Unresolved eigensystem.")
    if vectors[:, 0].sum() < 0:
        vectors[:, 0] *= -1
    return Line(a, values, vectors)


def switched(v):
    return (1-v[0], *v[1:])


def connecting_rows(before, after, direction):
    """Endpoint pairs that change only their first bit without resolving its value."""
    original = np.flatnonzero(before.arm.words[:, 0] == (direction < 0))
    transferred = np.flatnonzero(after.arm.words[:, 0] == (direction > 0))
    np.testing.assert_array_equal(before.arm.words[original, 1:], after.arm.words[transferred, 1:])
    return original, transferred


def readout(counts, n=N):
    """Use only the two quadratures. Measure the loading phase at zero wait."""
    x = np.asarray(counts)
    if x.shape != (len(DELAYS), 2) or np.any((x < 0) | (x > n)):
        raise ValueError("Invalid pair of detector panels.")
    hands = 2*x/n-1
    z = hands[:, 0]+1j*hands[:, 1]
    # The sideband term is a bound on complex visibility, independent
    # of the loading phase, over all eight registered settings.
    radius = 2*sqrt(log(2*PANELS/.01)/n)+.0005
    strength = float(min(abs(z)))
    if strength <= 2*radius:
        raise ValueError("The two strict alternatives have no resolved coherence.")
    error = 2*asin(radius/strength)
    angles = np.angle(z*z[0].conjugate())
    errors = (-error, error)
    last = 0.
    for j in range(1, len(DELAYS)):
        angle = angles[j]
        if j == 1:
            if abs(angle)+error >= pi:
                raise ValueError("Principal phase unresolved.")
        else:
            angle += 2*pi*round((2*last-angle)/(2*pi))
            errors = doubled_errors(errors, angle-2*last, error, "The clock refuses a common line.")
        last = angle
    return ((last-error)/(H*DELAYS[-1]), (last+error)/(H*DELAYS[-1]))


def replay(m, direction, gain=1., vacancies=True):
    """Both sharp histories, parallel filters, full drift and one local comparison."""
    from .medium_bounds import bounds

    word = tuple(map(int, WORDS[m, direction]))
    launches = medium_source.load(word, tuple(1-x for x in word), vacancies=vacancies)
    ready = line(m, 0, gain)
    spent = line(m, direction, gain)
    inputs = (word, switched(word))
    readings, panels = [], []
    minimum, sideband = 1., 0.
    for arm, shift, initial in zip((ready, spent), (0, direction), inputs, strict=True):
        lo, hi = bounds(m, shift, gain)
        if max(abs(arm.energy-float(x)) for x in (lo, hi)) > TAIL:
            raise ArithmeticError("Tuning disagrees with the positive-vector bound.")
        panels.append(arm.arm.contacts(arm.ground))
        projected, signal, side = arm.project(initial)
        minimum, sideband = min(minimum, signal), max(sideband, side)
        readings.append(projected)

    # In each sector both arms have identical columns in complementary order.
    # Select the recorded cut without resolving which source stock moved.
    p, q = readings
    probability = sum(abs(a)**2*np.linalg.norm(v)**4 for a, v in zip(launches, readings))
    leakage = 2*sqrt(2*sideband/minimum)
    if leakage > .0005:
        raise ArithmeticError("Counter contamination exceeds the clock budget.")
    i, j = connecting_rows(ready, spent, direction)
    # The unmeasured side of the connector is the complement. Hence the
    # transfer element is a square, not an absolute square for complex hands.
    first = ready.arm.position(word)
    second = spent.arm.position(switched(word))
    before = ready.ground[first]**2
    after = spent.ground[second]**2
    # Freeze the sharp inputs at the unit gain before comparing changed gain.
    if gain == 1:
        best = np.maximum(0., np.minimum(ready.ground[i]**2, spent.ground[j]**2)).max()
        if min(before, after) < best-1e-10:
            raise ValueError("The launch selection rule changed.")
    transfer = (ready.ground[i]@spent.ground[j])**2
    contrast = 2*before*after*transfer/(before**2+after**2)

    exposure = H*DELAYS
    x = ready.modes[i] @ (p[:, None]*np.exp(-1j*np.outer(ready.energies, exposure)))
    y = spent.modes[j] @ (q[:, None]*np.exp(-1j*np.outer(spent.energies, exposure)))
    connector = np.exp(1j*CONNECTOR*(exposure+H*(DURATION-1)*REPEATS))
    visibility = (2*launches[0]*np.conj(launches[1])*connector
                  * np.sum(y.conj()*x, axis=0)**2/probability)
    if np.max(abs(abs(visibility)-contrast)) > .0005:
        raise ArithmeticError("The timed transfer failed the coherence bound.")
    chances = (1+np.column_stack((visibility.real, visibility.imag)))/2
    rng = np.random.default_rng(2026120113+100*m+direction+int(10*gain))
    counts = rng.binomial(N, chances)
    interval = readout(counts)

    work = (panels[1][0]-panels[0][0]).sum()/36
    exchange = gain*(panels[1][1]-panels[0][1]).sum()
    delta = spent.energy-ready.energy
    if abs(delta-work-exchange) > 1e-10:
        raise ArithmeticError("Local energies disagree with the release lines.")
    if not interval[0] < CONNECTOR+2*delta < interval[1]:
        raise ArithmeticError("Seeded control missed the paired clock.")
    density = (spent.ground**2@spent.arm.words-ready.ground**2@ready.arm.words)
    return dict(size=m, added=direction, gain=gain, excess=delta,
                electric=float(work), exchange=float(exchange), pair=CONNECTOR+2*delta,
                herald=float(probability), transfer=float(transfer), contrast=float(contrast),
                density=density.tolist(), contamination=leakage,
                measured=list(map(float, interval)))


def two_directions(m, gain):
    """Cancel the signed assignment without assuming equality in the two directions."""
    add, remove = (replay(m, s, gain) for s in (1, -1))
    readings = (np.array(add["measured"])+remove["measured"]-2*CONNECTOR)/4
    return dict(add=add, remove=remove, centered=(add["excess"]+remove["excess"])/2,
                interval=readings.tolist())


if __name__ == "__main__":
    import json
    for m in (8, 12):
        for gain in (1., .5):
            print(json.dumps(two_directions(m, gain), indent=2))
