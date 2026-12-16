"""Distinguish preloaded electric work from the work of moving one lower."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import expm

from .... import dynamics as law
from .. import leaves

RADIUS = 66
STOPS = (1, 3, 7, 15, 31)


def setup(preloaded):
    # Shift the path indices by RADIUS to use nonnegative word addresses.
    sites = np.arange(2*RADIUS)
    ballot = np.where(sites % 2, 2*RADIUS+sites, 2*RADIUS-sites)
    links = sorted(range(len(sites)-1),
                   key=lambda j: sorted((ballot[j], ballot[j+1]), reverse=True), reverse=True)
    edges = [(j, j+1) for j in links]
    field = []
    for j in links:
        start = j-RADIUS
        depth = min(abs(start), abs(start+1))
        value = (1+depth % 2)*(1 if start < 0 else -1)
        field.append(value if preloaded else 0)
    labels = [4]*len(sites)
    labels[RADIUS:RADIUS+2] = [6, 0]
    state = law.primary(labels, edges, field)
    branches = {}
    for (word, flux, tape), z in state.items():
        cohort = branches.setdefault(tape, {})
        cohort[word.index(5)] = word, flux, z
    if len(branches) != 2 or any(set(row) != {RADIUS, RADIUS+1} for row in branches.values()):
        raise ArithmeticError("Unexpected primary")
    one, two = branches.values()
    if one != two or one[RADIUS][2] != -one[RADIUS+1][2]:
        raise ArithmeticError("Check orientation")
    sector = law.Sector(edges, dict(enumerate(one[RADIUS][0])), field)
    for position, (word, flux, _) in one.items():
        if sector.fluxes[sector.words.index(word)] != flux:
            raise ArithmeticError(f"Exterior at {position}")
    if len(sector.layers) != 2 or any(links[i] % 2 != t for t, group in enumerate(sector.layers)
                                      for i in group):
        raise ArithmeticError("Check alternating ballots")
    return sector


def fourier(sweeps, marked=False, size=128):
    """Independently multiply the two depth blocks on each pitch."""
    if 2*sweeps+1 >= min(size, RADIUS):
        raise ValueError("Increase the padding")
    k = 2*np.pi*np.fft.fftfreq(size)
    g = leaves.RATE
    d = 1/72
    w = np.hypot(g, d)
    c, b, s = np.cos(w), d*np.sin(w)/w, g*np.sin(w)/w
    step = np.array([[c+1j*b, 1j*s], [1j*s, c-1j*b]])
    second = np.tile(step, (size, 1, 1))
    second[:, 0, 1] *= np.exp(-1j*k)
    second[:, 1, 0] *= np.exp(1j*k)
    cycle = second @ step
    dispersion = 1-2*b*b-s*s*(1+np.cos(k))
    if np.max(abs(np.trace(cycle, axis1=1, axis2=2)/2-dispersion)) > 1e-12:
        raise ArithmeticError("Wrong dispersion")
    evolved = np.fft.ifft(np.linalg.matrix_power(cycle, sweeps), axis=0)
    if marked:
        probability = (abs(evolved)**2).sum(axis=2)/2
    else:
        probability = abs(evolved @ np.array([1., -1.]))**2/2
    x = np.arange(-RADIUS, RADIUS)
    return probability[(x//2) % size, x % 2]


@dataclass
class Report:
    distances: np.ndarray
    prepayment: float
    formation: float
    switches: np.ndarray
    distribution: dict

    def stop(self, t):
        p = self.distribution[t]
        charge = self.switches[:2*t]
        return dict(second=float(p @ self.distances**2/t**2),
                    mean=float(p @ self.distances), activate=float(charge[0, 0]),
                    net=float(charge[:, 0].sum()-self.switches[2*t, 1]),
                    supplied=float(charge[:, 0].clip(min=0).sum()))


def solve(preloaded, marked, sector=None):
    if sector is None:
        sector = setup(preloaded)
    x = np.array([w.index(5)-RADIUS for w in sector.words])
    d = abs(x)
    paid = 6*sector.electric
    changed = (d % 2)/6 if preloaded else d/2
    if np.max(abs(paid-paid[0]-changed)) > 1e-11:
        raise ArithmeticError("Electric comparison")
    packet = np.eye(len(x))[:, [0, int(np.flatnonzero(x == 1)[0])]]
    packet = packet/np.sqrt(2) if marked else packet @ np.array([[1], [-1]])/np.sqrt(2)
    deposit = float(paid[0])
    after = float(paid @ (abs(packet)**2).sum(axis=1))
    initial = packet.copy()
    operators = [expm(-1j*sector._generator(m)) for m in sector.layers]
    readings = {}
    switches = []
    def exchange(components, group):
        copies = components.shape[1]
        return sum(sector.work(v*np.sqrt(copies), group)["exchange"]
                   for v in components.T)/copies

    last = 0.
    for step in range(2*max(STOPS)+1):
        field = float(paid @ (abs(packet)**2).sum(axis=1))
        if step//2 in STOPS and step % 2 == 0:
            s = step//2
            recorded = (abs(packet[np.argsort(x)])**2).sum(axis=1)
            readings[s] = recorded
            if abs(field-after-sum(v[0] for v in switches)+last) > 2e-10:
                raise ArithmeticError("Unreturned field work")
            if s == max(STOPS):
                for start, v in zip(initial.T, packet.T, strict=True):
                    weight = np.linalg.norm(start)
                    if np.linalg.norm(weight*sector.evolve(step, start/weight)-v) > 2e-10:
                        raise ArithmeticError("Registered release mismatch")
        j = step % 2
        group = sector.layers[j]
        bank = exchange(packet, group)
        switches.append((bank-last, last))
        packet = operators[j] @ packet
        last = exchange(packet, group)
    return Report(abs(np.arange(-RADIUS, RADIUS)), deposit, after-deposit,
                  np.array(switches), readings)


def experiment():
    reports = {}
    for loaded in (False, True):
        sector = setup(loaded)
        for marked in (False, True):
            result = solve(loaded, marked, sector)
            rng = np.random.default_rng([2026120113, 60, int(loaded), int(marked)])
            errors = []
            for t, p in result.distribution.items():
                frequencies = rng.multinomial(leaves.TRIALS, p/p.sum())/leaves.TRIALS
                prediction = fourier(t, marked) if loaded else p
                if loaded and np.max(abs(prediction-p)) > 2e-11:
                    raise ArithmeticError("Dispersion mismatch")
                errors.append(float(np.max(abs(prediction-frequencies))))
            if max(errors) > leaves.RADIUS:
                raise ArithmeticError("Missed terminal counts")
            reports[loaded, marked] = dict(deposit=result.prepayment, birth=result.formation,
                                             error=max(errors), **result.stop(max(STOPS)))
    return reports


if __name__ == "__main__":
    print(experiment())
