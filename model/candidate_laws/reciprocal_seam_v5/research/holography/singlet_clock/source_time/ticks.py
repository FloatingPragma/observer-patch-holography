"""Stop a running HY oscillator at ticks of the paired tally on the same tree."""

from functools import cache

import numpy as np

from ...common.settled.raytensor.clockpath import probe
from ...common.settled.skyflight import shared
from .. import records, replay
from ..dimer import guides
from .flight import sky

N = 1 << 44
DELAY = 144
DATES = (1, 2, 3, 5)
SEED = 9071602


@cache
def hardware():
    table = guides.columns()
    pulse = np.stack((table[0, 1, 4], table[-1, 4, 1][::-1]), axis=1)
    idle = table[-1, 4, 4][0] / table[0, 4, 4][0]
    probe.close(pulse, probe.pulse_pair())
    probe.close(idle, np.exp(-1j/108))
    # Common prices on XZ, UT and TH cancel. Verify both columns throughout.
    for j in range(5):
        gate = probe.pulse((j,))[:12, :12]
        probe.close(gate, np.kron(sky.pulses()[j], np.diag([1, idle]))*np.exp(-5j/108))
    swap = np.stack((table[0, 0, 4], table[0, 4, 0][::-1]), axis=1)
    probe.close(swap @ swap, np.eye(2)[::-1])
    probe.close(abs(swap[:, 1])**2, [.5, .5])
    return pulse, idle, swap


def visits(word, service):
    """Probability, polar report, transverse bit and duration of every branch."""
    _, _, swap = hardware()
    code, yes, no = sky.analysis(1, "X")
    route = (0, 0, 1, 1) + tuple(1-int(i) for i in word) + code
    neutral = np.eye(6, dtype=complex)[0]
    for j in route:
        neutral[j:j+2] = swap @ neutral[j:j+2]
    seats = np.array([(0, *yes), (*no, 5)])
    p = abs(neutral[seats])**2
    probe.close(p, shared.joint(word))
    probe.close(p, shared.joint(word, True))
    for (sign, k), probability in np.ndenumerate(p):
        for bit in (0, 1):
            # Two visits per link back to D, a DB split, then restore D.
            cost = len(route) + 2*int(seats[sign, k]) + 1 + 2*bit
            assert not service or cost <= service
            yield probability/2, sign, bit, service or cost


def weights(word, service, extra):
    """Sum the phase factors by polar equality and transverse increment."""
    _, idle, _ = hardware()
    branches = list(visits(word, service))
    same = np.zeros(3, complex)
    different = 0j
    for p, s, b, n in branches:
        for q, t, c, m in branches:
            mass = p*q*idle**(n+m+extra)
            if s == t:
                same[1+b-c] += mass
            else:
                different += mass
    return same, different


def stop(word, service, extra):
    """Accumulate the paths first stopped at each pair, without normalizing survivors."""
    same, different = weights(word, service, extra)
    # Worst disagreement probability is 15/128. Omitted mass < 2e-17.
    alive = np.ones(1, complex)
    fringe = 0j
    for step in range(1, 321):
        fringe += different*alive.sum()
        alive = np.convolve(alive, same)
        fringe += alive[step]
        alive[step] = 0
    return fringe


def rates(fringe, size=3, *, copied=False):
    pulse, idle, _ = hardware()
    paths = pulse[1, :]*pulse[:, 0]
    base = np.vdot(paths, paths).real
    cross = 0j if copied else 2*paths[1]*paths[0].conjugate()
    return base + (cross*fringe*idle**(DELAY*np.arange(size))).real


def experiment():
    rng = np.random.default_rng(SEED)

    def sample(p):
        return rng.binomial(N, np.round(p, 10)).tolist()

    reference = sample(rates(1, 4))
    erased = sample(rates(1, 4, copied=True))
    runs = []
    for service in (40, 80, 0):
        for word in shared.WORDS:
            fringe = stop(word, service, 0)
            runs.append(dict(word=word, service=service,
                             ticks=[sample(rates(fringe**k)) for k in DATES],
                             extra=sample(rates(stop(word, service, DELAY)))))
    # Extension after the first experiment. Preserve the earlier samples.
    for row in runs:
        key = row["word"], row["service"]
        same, different = weights(*key, 0)
        row["pair"] = sample(rates(same.sum()+different))
        row["twice"] = sample(rates(stop(*key, 2*DELAY)))
    source = probe.registration()
    source["stock_transfers"] = [move[:3] for move in source["stock_transfers"]]
    return dict(**source, version=replay.VERSION, n=N, seed=SEED,
                delay=DELAY, dates=list(DATES), reference=reference, copied=erased, runs=runs)


if __name__ == "__main__":
    records.save("source_time/ticks.json", experiment())
