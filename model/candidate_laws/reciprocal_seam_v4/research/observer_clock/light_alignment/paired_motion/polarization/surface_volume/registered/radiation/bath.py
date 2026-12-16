"""One electric phase kick at each passage through a source gate."""

from dataclasses import dataclass

import numpy as np


def incidence(chart, gates, retain):
    """Keep the known faces. Fix exterior flux, or omit exposed links."""
    # chart.index also contains cancelled internal darts of merged faces.
    links = sorted({tuple(sorted(d)) for rim in chart.boundary for d in rim
                    if retain or d[::-1] in chart.index})
    columns = {e: k for k, e in enumerate(links)}
    curl = np.zeros((len(chart.area), len(links)))
    for i, rim in enumerate(chart.boundary):
        for d in rim:
            j = columns.get(tuple(sorted(d)))
            if j is not None:
                curl[i, j] += 1 if d[0] < d[1] else -1
    turns = np.zeros((len(links), len(gates)))
    for k, d in enumerate(gates):
        turns[columns[tuple(sorted(d))], k] = 1 if d[0] < d[1] else -1
    return curl, turns


@dataclass(frozen=True)
class Spectrum:
    omega: np.ndarray
    quanta: np.ndarray

    def phase(self, t, temperature=0.):
        """Vacuum or Gaussian thermal field. Return complex interference."""
        if temperature < 0:
            raise ValueError("Check field temperature")
        a = self.omega*t
        scale = 1. if temperature == 0 else 1/np.tanh(self.omega/(2*temperature))
        return np.exp(self.quanta @ (scale*(np.cos(a)-1)-1j*np.sin(a)))

    def energy(self, t=0):
        """Principal field work, polarized between a kick and its delayed copy."""
        return (self.quanta*self.omega) @ np.exp(-1j*t*self.omega)

    def report(self):
        amount = self.quanta.sum()
        return dict(number=amount, elastic=np.exp(-amount),
                    centred=self.quanta @ np.sin(self.omega), log=self.energy().real)


@dataclass(frozen=True)
class Modes:
    omega: np.ndarray
    amplitudes: np.ndarray

    def spectrum(self, signs):
        # The two kicks share the field. Combine before squaring.
        return Spectrum(self.omega, (self.amplitudes @ signs)**2)


def resolve(chart, gates, retain):
    curl, turns = incidence(chart, gates, retain)
    h, kappa = 1/3, 18
    gain = 1/6
    magnetic = curl/np.sqrt(np.asarray(chart.area))[:, None]
    x, modes = np.linalg.eigh(h*h*(magnetic @ magnetic.T))
    if x.min() < -1e-12 or x.max() > 4/3+1e-12:
        raise ValueError("Outside positive oscillator branch")
    kick = -gain*kappa*(modes.T @ (magnetic @ turns))
    if np.linalg.norm(kick[x < 1e-12]) > 1e-10:
        raise ValueError("Unresolved stationary component")
    live = x >= 1e-12
    omega = 2*np.arcsin(np.sqrt(x[live])/2)
    amplitude = kick[live]*np.sqrt(h/(2*kappa*np.sin(omega)))[:, None]
    return Modes(omega, amplitude)


def analyser(field, energy, counts, writes, phase, static=0.):
    """Run the two balanced transfers with the same controlled displacement."""
    free = np.exp(-1j*(energy*counts+static*writes))
    response = phase*free*field.phase(writes)
    p = (1+response.real)/2
    initial = field.energy().real
    overlap = field.energy(writes)
    returned = (initial-overlap.real)/2
    delivered = (initial-(response*overlap).real)/2+static*(1-p)
    target = energy*(1-p)
    return dict(probability=p, return_field=returned,
                target_field=delivered, target=target,
                charge_work=[energy/2, target-energy/2],
                field_work=[(initial+static)/2, returned+delivered-(initial+static)/2])
