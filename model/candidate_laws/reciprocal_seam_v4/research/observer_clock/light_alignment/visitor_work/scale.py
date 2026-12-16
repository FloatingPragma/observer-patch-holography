"""Independently infer and read the active period work. Count every stopped copy."""

from math import log, sqrt

import numpy as np

from . import native


ATTEMPTS = 2**34
RISK = .0002
DEPTH = 14
PASSES = 10
TAIL = 139*(2/(2**DEPTH*.001))**PASSES


def filter_outputs(u, v, bins=32):
    """Coherent waiting-time reference. All frequencies are output ports."""
    states = [v]
    for _ in range(bins-1):
        states.append(u @ states[-1])
    out = np.fft.fft(states, axis=0)/bins
    np.testing.assert_allclose(np.vdot(out, out), np.vdot(v, v), rtol=0, atol=1e-11)
    return out


def prepare(visitor):
    """Pilot on a separate release. Keep its most frequent port on three fresh passes."""
    u = visitor.evolve(3, np.eye(len(visitor.sector.words), dtype=complex))
    start = visitor.injection @ np.ones(20)/np.sqrt(20)
    pilot = filter_outputs(u, start)
    frequencies = np.sum(abs(pilot)**2, axis=1)
    rng = np.random.default_rng([2026120202, 1370899760, 32])
    counts = rng.multinomial(2**16, frequencies)
    port = int(counts.argmax())
    v = start
    rates = []
    for _ in range(3):
        v = filter_outputs(u, v)[port]
        rates.append(float(np.vdot(v, v).real))
    return u, v/np.linalg.norm(v), dict(port=port, pilot=counts, survival=rates)


def dephase(u, v, depth=DEPTH, passes=PASSES):
    """Average over sums of independent uniform waits, without a phase estimate."""
    rho = np.outer(v, v.conj())
    powers = [u]
    for _ in range(depth-1):
        powers.append(powers[-1] @ powers[-1])
    for _ in range(passes):
        for power in powers:
            rho = (rho+power @ rho @ power.conj().T)/2
    np.testing.assert_allclose(rho.trace(), 1., rtol=0, atol=1e-8)
    return rho/rho.trace()


def band(n):
    return sqrt(log(2/RISK)/(2*n))


def home_interval(hits, accepted):
    excess = .506485-hits/accepted+band(accepted)+TAIL+1e-8
    if excess < 0:
        raise ValueError("The home reading exceeds the declared stationary maximum")
    return dict(missing=min(1., excess/.01223), low=.141067-4*TAIL-1e-8,
                high=.141069+14*excess+4*TAIL+1e-8)


def work_meter(visitor, rho, acceptance):
    s = visitor.sector
    rng = np.random.default_rng([2026120202, 1370901816, 6])
    values = []
    fields = []
    records = []
    widths = []
    for layer, gate in zip(s.layers, visitor.gates, strict=True):
        # Independent preparations for the flux pattern and each exchange sign.
        n = int(rng.binomial(ATTEMPTS, acceptance))
        distribution = rho.diagonal().real
        if distribution.min() < -1e-12:
            raise ValueError("Check field probabilities")
        prices, indices = np.unique(s.electric, return_inverse=True)
        probabilities = np.bincount(indices.ravel(), weights=np.maximum(distribution, 0.))
        counts = rng.multinomial(n, probabilities)
        field = float(counts @ prices/n)
        fields.append(field)
        widths.append(float(np.ptp(prices))*band(n))
        swaps = []
        score = 0.
        for k in layer:
            n = int(rng.binomial(ATTEMPTS, acceptance))
            mean = np.trace(rho[s.swaps[k]]).real
            odd = int(rng.binomial(n, (1-mean)/2))
            swaps.append([odd, n-odd, ATTEMPTS-n])
            score += 2*native.dynamics.RATE*odd/n
            widths.append(2*native.dynamics.RATE*band(n))
        records.append(dict(fields=counts, missed=ATTEMPTS-int(counts.sum()), signs=swaps))
        values.append(field+score)
        operator = native.guide.advance(gate, np.eye(len(rho), dtype=complex))
        rho = operator @ rho @ operator.conj().T
    return dict(mean=float(np.mean(values)), radius=sum(widths)/3+1e-8,
                field=float(np.mean(fields)), active=values, records=records)


def compare(visitor):
    if visitor.stock != 5:
        raise ValueError("The home bound uses a lower")
    u, v, pilot = prepare(visitor)
    accept = pilot["survival"][-1]
    rho = dephase(u, v)
    position = float(rho.diagonal().real @ visitor.labels[:, -1])
    rng = np.random.default_rng([2026120202, 1370899760, 10])
    n = int(rng.binomial(ATTEMPTS, accept))
    hits = int(rng.binomial(n, position))
    estimate = home_interval(hits, n)
    direct = work_meter(visitor, rho, accept)
    return dict(preparation=pilot, attempts=ATTEMPTS, tail=TAIL, counts=[hits, n-hits, ATTEMPTS-n],
                position=position, bound=estimate, meter=direct)
