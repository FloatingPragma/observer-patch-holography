"""Read the same added charge locally and in its initial constant mode."""

import json

import numpy as np
from scipy.sparse import bmat
from scipy.sparse.linalg import expm_multiply

from ... import survey
from .. import motion, transport
from ..electric_turn import pulse
from ..fixed_fork import fork
from . import chart

PILOT = (8, 1/16)
RESERVED = (11, 3/64)
TAGS = np.array([[1., 1.], [1., -1.]])/np.sqrt(2)


def links(ports, vector=True):
    q = ports.operator(coherent=vector).tocoo()
    n = len(ports.positions)
    a = ports.positions[q.row % n]
    b = ports.positions[q.col % n]
    return q, np.cross(a, b)[:, 0]/2


def generator(data, prices, beta, derivative=False):
    q, area = data
    driven = q.copy()
    driven.data *= np.exp(1j*beta*area)
    if derivative:
        driven.data *= 1j*area
        prices = (0., 0.)
    return transport.hamiltonian(driven.tocsr(), prices)


def instrument(ports, centre, vector=True):
    links_count, gain = fork.capacity(ports.limit)
    values = np.diag(fork.Fork(links_count, None).modes(gain, 0.)).real
    prices = values[1:3]-values[0]
    data = links(ports, vector)
    h = generator(data, prices, 0.)
    s = pulse.ends(ports)[0]
    np.testing.assert_allclose(h @ s, prices[1]*s, atol=1e-13, rtol=0)
    seat = np.column_stack([ports.packet(centre, k) for k in (0, 1)])
    readers = np.column_stack((s, np.vstack((0*seat, seat))))
    return data, prices, readers


def slope(data, prices, readers, time):
    """Evolve both the launch and its derivative at zero loop phase."""
    h = generator(data, prices, 0.)
    dh = generator(data, prices, 0., derivative=True)
    lifted = bmat([[h, None], [dh, h]], format="csr")
    s = readers[:, :2] @ TAGS
    wave, delta = np.split(expm_multiply(-1j*time*lifted, np.vstack((s, 0*s))), 2)
    a, b = [readers.conj().T @ x for x in (wave, delta)]
    # Uniform choice between the two tag seats cancels the factor two.
    return (a.conj()*b).real.reshape(2, 2, 2).sum(axis=1)


def probabilities(h, time, filled, readers):
    """Propagate the four readers back to both full initial inventories."""
    v = expm_multiply(1j*time*h, readers)
    background = np.sum(abs(filled.conj().T @ v)**2, axis=0)
    added = abs(v.conj().T @ (readers[:, :2] @ TAGS))**2
    rates = (background[:, None]+added).reshape(2, 2, 2)
    return rates.mean(axis=1)


def compare(ports, centre, rng):
    data, prices, readers = instrument(ports, centre)
    h = generator(data, prices, 0.)
    values, basis = np.linalg.eigh(h.toarray())
    filled = basis[:, values < 0]
    if 2*filled.shape[1] != len(values) or np.linalg.norm(filled.conj().T @ readers[:, :2]) > 1e-11:
        raise ValueError("Check the resting addition against the occupied inventory")
    change = slope(data, prices, readers, PILOT[0])
    if max(abs(change[0])) > 1e-12 or abs(np.diff(change[1])[0]) < 1e-4:
        raise ValueError("Check the local response and the resting null")
    results = dict(slope=change)
    for name, (time, beta) in zip(("pilot", "reserved"), (PILOT, RESERVED), strict=True):
        rates = np.array([probabilities(generator(data, prices, sign*beta), time,
                                        filled, readers) for sign in (1, -1)])
        np.testing.assert_allclose(rates[0], rates[1, :, ::-1], atol=1e-12, rtol=0)
        counts = motion.draw(rng, rates)
        frequencies = counts/motion.COPIES
        if np.max(abs(frequencies-rates)) > motion.pad():
            raise ValueError("Check the loaded bank frequencies")
        error = np.max(abs(frequencies[0]-frequencies[1, :, ::-1]))
        if error > 2*motion.pad():
            raise ValueError("Reversal failed the observer comparison")
        difference = frequencies[:, :, 0]-frequencies[:, :, 1]
        if name == "pilot" and np.min(abs(difference[:, 1])) <= 2*motion.pad():
            raise ValueError("No resolved local comparison")
        results[name] = dict(counts=counts, difference=difference, reversal_error=error)
    return results


def run():
    data = survey.recover()
    records = dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                   contacts=survey.screen_patch.PIN, shots=motion.COPIES, homes={})
    for j, home in enumerate(data.homes):
        part, _, census = chart.census(transport.build(data, optical=j == 0))
        rng = np.random.default_rng([2026120202, home, 14])
        records["homes"][home] = compare(part, census["centre"], rng)
    return records


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
