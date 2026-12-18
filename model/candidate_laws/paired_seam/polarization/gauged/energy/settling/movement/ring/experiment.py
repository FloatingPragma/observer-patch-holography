"""Check the return predictions and persistence without a spectral completeness premise."""

from math import sqrt

import numpy as np
from scipy.sparse.linalg import eigsh

from .launch import fourier, prepare
from .predict import ERROR, LOCAL_ERROR, TICKS, individual, lower, repetitions
from .replay import comparison
from .world import COUNTS, world


# Equal intervals within one early exposure. At twice the time do twice the checks.
CHECKS = 2**64
TICK = .011


def lines(h, size=5):
    """Use a small approximately invariant subspace. Check the residual on the full matrix."""
    start = np.random.default_rng(42).standard_normal(h.shape[0])
    _, v = eigsh(h, k=size+3, which="SA", v0=start, tol=1e-11)
    q, _ = np.linalg.qr(v)
    energies, u = np.linalg.eigh(q.conj().T @ (h @ q))
    vectors, energies = q @ u[:, :size], energies[:size]
    residual = float(np.linalg.norm(h @ vectors-vectors*energies))
    gram = float(np.linalg.norm(vectors.conj().T @ vectors-np.eye(size)))
    norm = float(abs(h).sum(axis=1).max())
    bound = residual+2*gram*(norm+abs(energies).max())+1e-9
    if gram > 1e-10 or bound > 1e-7:
        raise ArithmeticError("Unresolved stationary subspace")
    return energies, vectors, bound


def loss(n, dimension, ticks):
    return 5000*n*dimension*(ticks*TICK)**2/CHECKS


def early_scores(h, n, localized, energies, vectors, residual):
    """An envelope for the return amplitude in each mode including the entire complement."""
    overlap = vectors.conj().T @ localized
    outside = np.linalg.norm(localized-vectors @ overlap, ord=2)**2
    occupied = overlap @ fourier()
    weights = abs(occupied)**2
    missing = np.maximum(0., 1-weights.sum(axis=0))
    scores = {}
    weakest = {}
    for tick in TICKS:
        t = tick*TICK
        phases = np.exp(-1j*t*(energies-energies[0]))
        reference = weights.T @ phases
        width = 3*t*residual+1e-9+loss(n, h.shape[0], tick)
        radius = sqrt(2)*ERROR
        scores[tick] = lower(reference, radius, spread=missing+width+radius)
        d = overlap.conj().T @ (phases[:, None]*overlap)
        weakest[tick] = float(min(individual(d, spread=outside+width+5*sqrt(2)*LOCAL_ERROR)))
    return scores, weakest


def persistence(h, n, localized, vectors, residual):
    """Any localized launch, any exposure through the last double appointment."""
    broken = np.repeat(COUNTS.max(axis=1) > 1, 13)
    part = vectors.conj().T @ localized
    outside = np.linalg.norm(localized-vectors @ part, axis=0).max()
    multiple = np.linalg.norm(vectors[broken], ord=2)
    last = max(TICKS)
    error = 2*last*TICK*residual+1e-9
    upper = float(multiple+outside+error)
    good = sqrt(max(0., 1-upper**2))-2*loss(n, h.shape[0], last)
    return float(max(0., good)**2)


def direct_ceiling(net, final, repair, *, field_kernel=None):
    """Use one approximate line for the original single route to B and launch at A."""
    w = world(net, final, repair, spread=False, field_kernel=field_kernel)
    h = w.generator
    localized, _ = prepare(net, final, w)
    _, line, residual = lines(h, size=1)
    v = line[:, 0]
    state = localized[:, 1]
    outside = np.linalg.norm(state-v*np.vdot(v, state))
    far = (COUNTS[:, 3] == 0) | (COUNTS[:, 4] == 0)
    moved = np.repeat((COUNTS.max(axis=1) == 1) & far, 13)
    last = max(TICKS)
    radius = np.linalg.norm(v[moved])+outside+2*last*TICK*residual+1e-9
    return float(min(1., radius+2*loss(len(final), h.shape[0], last))**2)


def report(net, final, repair, *, verbose=False, field_kernel=None):
    w = world(net, final, repair, spread=True, field_kernel=field_kernel)
    localized, preparation = prepare(net, final, w)
    h = w.generator
    n = len(final)
    energies, vectors, residual = lines(h, size=15)
    scores, weakest = early_scores(h, n, localized, energies, vectors, residual)
    floor = max(scores.values())
    each = max(weakest.values())
    result = {"ring": w.rim.ring, "receiver": w.rim.receiver, "paths": w.rim.paths,
              "outward": w.rim.outward.tolist(), "early_checks": CHECKS,
              "early_ticks": TICKS, "tick": TICK, "dimension": h.shape[0],
              "residual": residual, "far_lower": floor,
              "from_each_lower": each,
              "single_vacancy_lower": persistence(h, n, localized, vectors[:, :5], residual)}
    if floor:
        result["counts"] = repetitions(floor)
    if each:
        result["individual_counts"] = repetitions(each, each=True)
    if w.rim.charge:
        result["single_path_far_upper_from_A"] = direct_ceiling(
            net, final, repair, field_kernel=field_kernel)
    if verbose:
        result.update(preparation=preparation, lower_by_tick=scores, weakest_by_tick=weakest,
                      projected_check=comparison(w, localized, TICK),
                      relative_frequencies=((energies-energies[0])*TICK).tolist())
    return result
