"""Send a lower onto a stored weak singlet and count both orientation signs."""

from functools import cache
from itertools import combinations
import cmath
import json
from math import sqrt

import numpy as np
from scipy.linalg import expm

from . import orbital_balance as ob

PAIRS = tuple(combinations(range(12), 2))
# The minority stock is at i, with two identical majority stocks at j < k.
WORDS = tuple((i, j, k) for i in range(12) for j, k in PAIRS if i not in (j, k))
SHOTS = ob.SHOTS
SEED = 79044661258006
KEEP = 11/96


@cache
def chamber():
    """Unordered pair calculation of the 660-word projection."""
    _, chart, _ = ob.marker.geometry()
    index = {p: i for i, p in enumerate(PAIRS)}
    unit = np.eye(66, dtype=int)

    def lift(p):
        return [index[tuple(sorted((p[i], p[j])))] for i, j in PAIRS]

    h2 = np.zeros_like(unit)
    for i, j in ob.marker.frame_turns.CELL_SEAMS:
        p = np.arange(12)
        p[i], p[j] = j, i
        h2 += unit-unit[lift(p)]
    central = sum(ob.character(p)*unit[lift(p)] for p in chart[::2])
    odd = central-central[lift(ob.chamber()[2])]
    z = np.zeros((660, 66), dtype=int)
    for row, (i, j, k) in enumerate(WORDS):
        z[row, index[j, k]] = 2
        for other in (j, k):
            z[row, index[tuple(sorted((i, other)))]] = -1
    return h2, odd, z


def source(x, u):
    """Deliver to the vacant gateway, keeping the amplitude cost of that flag."""
    # For U at i, L at j, the normalized amplitude is (u_j-u_i)/sqrt(24).
    singlet = (u[None, :]-u[:, None])/sqrt(24)
    received = np.zeros((660, *u.shape[1:]), dtype=singlet.dtype)
    for row, (i, j, k) in enumerate(WORDS):
        if j == x or k == x:
            received[row] = singlet[i, k if j == x else j]
    return received


def select(received):
    h2, odd, z = chamber()
    incident = z.T@received/sqrt(66)
    accepted = odd@incident/30
    split = (h2@accepted-10*accepted)/sqrt(10)
    return incident, accepted, ((accepted-split)/2, (accepted+split)/2)


@cache
def dwell(t):
    return expm(-.5j*t*chamber()[0])


def clock(rng, x, field, gain):
    """Read both frequencies without identifying a line in either arm."""
    incident, accepted, _ = select(source(x, ob.reference(x)[:, 0]/2))
    history, readings = [], []
    for t in (0, .25, .5, 1, 2, 3):
        evolved = dwell(t*gain)@accepted/sqrt(KEEP)
        overlap = np.vdot(evolved, incident)*cmath.exp(1j*t*(field-3*gain))
        counts = ob.ladder.quadratures(rng, 0, abs(overlap), cmath.phase(overlap), SHOTS)
        readings.append(complex(counts[2]-counts[0], counts[3]-counts[1])/SHOTS/sqrt(KEEP))
        history.append(counts)
    eps = 2*sqrt(2/KEEP)*ob.RADIUS
    energies = ob.decode(readings, eps, field)
    first, second, third = readings[-3:]
    z = first**2-second
    predicted = first*second+z/abs(z)*(first.conjugate()*second-first)
    return dict(counts=history, energies=energies, third_error=abs(predicted-third))


def signs(x, columns):
    """Resolve the actual five-turn bins on all three positions together."""
    ordered = np.array(ob.WORDS)
    _, first = np.unique(ordered[:, 0], return_index=True)
    dest = ordered[ob.axes()[x][first], 0]
    index = {w: i for i, w in enumerate(WORDS)}
    shift = [index[dest[i], *sorted((dest[j], dest[k]))] for i, j, k in WORDS]
    orbit = [columns]
    for _ in range(4):
        orbit.append(orbit[-1][np.argsort(shift)])
    return np.fft.fft(orbit, axis=0)/5


def compare(rng, x):
    """Uniform mixture on the four inputs. Count every rejection and sign bin."""
    u = np.linalg.qr(ob.reference(x))[0]
    received = source(x, u)
    vacancy = np.linalg.norm(received)**2/4
    _, _, lines = select(received)
    z = chamber()[2]/sqrt(66)
    rates = []
    for line in lines:
        bins = signs(x, z@line)
        rates.append(np.sum(abs(bins)**2, axis=(1, 2))/4)
    rates = np.array(rates)
    partner = int(rng.binomial(SHOTS, .5))
    clear = int(rng.binomial(partner, vacancy))
    accepted = int(rng.binomial(clear, rates.sum()/vacancy))
    counts = rng.multinomial(accepted, rates.ravel()/rates.sum()).reshape(2, 5)
    return dict(trials=SHOTS, upper=partner, vacant=clear, accepted=accepted,
                counts=counts.tolist(), probabilities=rates.tolist())


def run():
    rng = np.random.default_rng(SEED)
    banks = {}
    for key, (_, slot, ports) in ob.ladder.source.RECEIVERS.items():
        field = ob.ladder.prepare(key)
        x = ports[slot]
        banks[key] = dict(port=x, field=field, selection=compare(rng, x),
                          ordinary=clock(rng, x, field, 1.), half=clock(rng, x, field, .5))
    return dict(seed=SEED, trials=SHOTS, banks=banks)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
