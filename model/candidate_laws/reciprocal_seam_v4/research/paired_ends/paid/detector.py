"""Terminal occupation measurements. No price is supplied to the reader."""

from math import cos, sin

import numpy as np

from .. import guide
from . import source

TRIALS = 2**50
SEED = 4077605816
PHASES = (1, -1, -1j, 1j)


def flight(n, side, ticks, axes, *, speed=1., handed=1):
    """Slow mirror pair under a common twist. The omitted fourth order term is bounded."""
    wait = 2**n
    m = side*source.spectrum(n)[0]*wait
    k = wait*speed*guide.RATE/2*sin(1/wait)
    # First two coordinates follow the input parity, the next two its opposite.
    move = k*(guide.SPIN[2] if axes == 1 else
              guide.SPIN[0]+handed*guide.SPIN[1]+guide.SPIN[2])
    h = np.block([[m*np.eye(2), move], [move, -m*np.eye(2)]])
    eig, basis = np.linalg.eigh(h)
    u = (basis*np.exp(-1j*ticks*eig)) @ basis.conj().T
    return u, np.exp(-1j*ticks*m)


def occupancy(u, side, loaded):
    """Both spins on the negative band are filled. A withdrawal removes spin up."""
    seats = np.repeat([side < 0, side > 0], 2).astype(float)
    if loaded:
        seats[0] += side
    return (u*seats) @ u.conj().T


def probabilities(n, side, *, speed=1., handed=1, copied=False):
    """One terminal yes/no instrument on each fresh release or matched blank."""
    arms, direct = [], []
    for ticks in (1, 2):
        u, parked = flight(n, side, ticks, 1, speed=speed)
        shots, survival = [], []
        for loaded in (False, True):
            flight_occ = occupancy(u, side, loaded)[0, 0].real
            held_occ = occupancy(np.eye(4), side, loaded)[0, 0].real
            # The identical occupied seas are invariant under the initial split.
            # Only the single occupation difference carries inter-rail coherence.
            cross = 0 if copied or not loaded else side*parked.conjugate()*u[0, 0]
            blank = int(side < 0)+occupancy(u, side, False)[0, 0].real
            average = (held_occ+flight_occ+blank)/4
            shots.append([average+(phase*cross).real/2 for phase in PHASES])
            survival.append(flight_occ)
        arms.append(shots)
        direct.append(survival)
    u, _ = flight(n, side, 3, 3, speed=speed, handed=handed)
    targets = np.array([[0, 1], [1, 1], [1, 1j]])/np.sqrt([[1], [2], [2]])
    spin = []
    for loaded in (False, True):
        other = occupancy(u, side, loaded)[2:, 2:]
        spin.append((targets.conj() @ other @ targets.T).diagonal().real)
    return dict(arms=np.array(arms), direct=np.array(direct), spin=np.array(spin))


def experiment(n, side, rng, *, filled=False, **control):
    p = source.matched() if filled else source.balance(n)
    angles = probabilities(n, side, **control)
    output = dict(n=n, side=side, filled=filled)

    def sample(rate, triggered=True):
        rate = np.asarray(rate)
        if not np.all((rate >= -1e-12) & (rate <= 1+1e-12)):
            raise ValueError("Nonphysical terminal probability")
        total = (rng.binomial(TRIALS, p["hit"], size=rate.shape)
                 if triggered else np.full(rate.shape, TRIALS, dtype=np.int64))
        hits = rng.binomial(total, np.clip(rate, 0, 1))
        return np.stack((total, hits), axis=-1)

    for name, rates in angles.items():
        # Blank and loaded trials use independent copies of the source flag.
        output[name] = sample(rates)
    # Colour transfers with equal electric readings. The second probe is the
    # neutral tag interfering against its idle seat after the same T counts.
    output["turn"] = sample(sin(guide.RATE)**2, False)
    output["supply"] = sample(source.neutral_rate(n), False)
    # After admission send the excess over a booked electric cut on a fresh copy.
    q = side*guide.CHARGE_THIRDS[5]
    phase = [((f+q)**2-f**2)/guide.PHASE_DENOMINATOR for f in (1, -1)]
    output["cut"] = sample((1+np.sin(phase))/2)
    output["outcomes"] = rng.multinomial(TRIALS, [p["hit"], p["other"], p["unchanged"]])
    return output
