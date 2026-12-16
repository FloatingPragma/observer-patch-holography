"""Electric coupling, occupied and empty spectral weights and probe outcomes."""

from dataclasses import dataclass

import numpy as np

from .... import guide
from ... import spatial
from ...packet.bank import profile
from .. import ORIGIN, Q, T, bench
from . import BINS, CONTACT, PHASES, TIMES, UNIT


@dataclass(frozen=True)
class Spectrum:
    energy: np.ndarray
    tap: np.ndarray
    sea: np.ndarray
    selected: int
    admission: float
    offer: np.ndarray


def spectrum(array, side, radius, change="common"):
    """A first-end contact on a sheet. The charged source has zero surface pitch."""
    if change not in ("common", "slow", "scalar") or side not in (1, -1):
        raise ValueError("Unknown motion or bank")
    if radius not in (1, 2):
        raise ValueError("Unknown aperture")
    indices = np.arange(-radius, radius+1)
    window = np.cos(np.pi*indices/(2*radius+2))**2/(radius+1)
    offsets = np.stack(np.meshgrid(indices, indices), axis=-1).reshape(-1, 2)
    surface = np.outer(window, window).ravel()
    phase = Q*(offsets @ np.array(array.shift))
    p = (phase[:, None]+2*np.pi*np.arange(array.period))/array.period
    lateral = np.repeat(Q*offsets, array.period, axis=0)
    k = np.column_stack((lateral, p.ravel()))
    y = T*spatial.SLOPE*np.sin(k)
    if change == "slow":
        y[:, 2] *= .9
    d = 1+np.sum((1-np.cos(k))**2, axis=1)/2
    link = d[:, None, None]*np.eye(bench.DEPTH)-2*np.eye(bench.DEPTH, k=-1)
    roots, modes = np.linalg.eigh(link[:, :, ::-1])
    internal = T*guide.RATE*array.coupling*roots/4
    norm = np.linalg.norm(y, axis=1)
    e = np.hypot(internal, norm[:, None])
    # Diagonal of the signed projector on the first seat with positive z label.
    longitudinal = norm if change == "scalar" else y[:, 2]
    base = modes[:, 0, :]**2*np.repeat(surface, array.period)[:, None]/array.period
    sign = np.array([1., -1.])[:, None, None]
    weights = base*(1+sign*longitudinal[:, None]/e)/2
    energies = sign*e
    if np.min(e) <= abs(array.fee):
        raise ValueError("Fee crosses the occupied reference")

    start = len(offsets)//2*array.period
    zero = slice(start, start+array.period)
    w = (profile(bench.DEPTH) @ modes[zero])**2/array.period
    fraction = (1+internal[zero]/e[zero])/2
    price = e[zero]+side*array.fee
    if np.min(np.minimum(abs(price), abs(1-price))) <= bench.WIDTH:
        raise ValueError("Pointer touches the charge gate")
    rows, cols = np.nonzero((price > 0) & (price < 1))
    if len(rows) != 1 or rows[0] != 0:
        raise ValueError("No isolated rest preparation")
    j = cols[0]
    admission = w[0, j]*fraction[0, j]
    chosen = np.ravel_multi_index((int(side < 0), start, j), energies.shape)
    offer = bench.accounts(w, e[zero], fraction, side*array.fee)
    return Spectrum(energies.ravel(), weights.ravel(), (energies < 0).ravel(),
                    int(chosen), float(admission), offer)


def flip_probability():
    """The two alternative cut readings are 0 and 3 before inserting a lower."""
    q = guide.CHARGE_THIRDS[5]
    price = CONTACT*(np.array([0, 3])[:, None]+q*np.array([0, 1]))**2
    turn = np.exp(-1j*price/guide.PHASE_DENOMINATOR)
    plus, minus = turn.mean(axis=0), (turn[0]-turn[1])/2
    if abs(plus[0]-plus[1])+abs(minus[0]+minus[1]) > 1e-12:
        raise ValueError("The cut no longer realizes a reflection")
    return float(abs(minus[0])**2)


def populations(spec, preparation):
    filled = spec.sea.copy()
    if preparation == "loaded":
        filled[spec.selected] ^= True
    elif preparation == "empty":
        filled[:] = False
    elif preparation not in ("sea", "orthogonal"):
        raise ValueError("Unknown preparation")
    # At zero pitch the spin opposite the collecting seat has zero weight.
    return spec.tap*filled, spec.tap*~filled


def characteristic(spec, preparation, times=TIMES):
    """Sum every particle and vacancy line at the two-contact delay."""
    occupied, vacant = populations(spec, preparation)
    evolve = np.exp(-1j*np.outer(times, spec.energy))
    return (2*occupied.sum()-1)**2+4*(evolve @ vacant)*(evolve.conj() @ occupied)


def echoes(spec, preparation, splitting):
    p = flip_probability()
    fringe = np.exp(1j*splitting*np.array(TIMES))*characteristic(spec, preparation)
    return 2*p*(1-p)*(1-(fringe[:, None]*PHASES).real)


def work(spec, preparation):
    """Conditional on a visitor flip. Tail events stay in the total and the mean."""
    filled, empty = populations(spec, preparation)
    h = spec.energy
    a, b = filled.sum(), empty.sum()
    mean = 4*(a*(empty @ h)-b*(filled @ h))
    if h.max()-h.min()+bench.WIDTH >= 511:
        raise ValueError("Insufficient reserve")
    limit = (BINS+.5)/UNIT
    # A true transfer costs at least min(empty energy) minus max(filled energy).
    hi = max(h[filled > 0])
    lo = min(h[empty > 0])
    if hi > lo+1e-10:
        raise ValueError("Input is not a lowest preparation at this stock")
    outgoing = (empty > 0) & (h <= hi+limit+bench.WIDTH)
    incoming = (filled > 0) & (h >= lo-limit-bench.WIDTH)
    cost = h[outgoing, None]-h[incoming]
    amounts = 4*empty[outgoing, None]*filled[incoming]
    line = np.rint(cost*UNIT).astype(int)
    if np.any(abs(cost*UNIT-line) >= .5-UNIT*bench.WIDTH):
        raise ValueError("Resolve a work bin at the pointer edge")
    take = line <= BINS
    bins = np.bincount(line[take], weights=amounts[take], minlength=BINS+1)
    bins[0] += (2*a-1)**2
    return np.r_[bins, 1-bins.sum()], float(mean)
