"""An energy comparison using electric reports and signs at fixed appointments."""

from math import ceil, comb, pi, sqrt

import numpy as np
from scipy.sparse import diags

from ..bearings import survey
from ..joint_price import bath
from ..pair_source import pulse
from . import probe


def instruments():
    """Choose positive axes from the reported response, up to orthogonal degeneracies."""
    records, _ = survey.acquire()
    graph = survey.reconstruct(records)
    b = bath.H*graph.edges @ diags(np.sqrt(6/graph.area6))
    values, modes = np.linalg.eigh((b.T @ b).toarray())
    if not (abs(values[0]) < 1e-12 and values[1] >= 1/400 and values[-1] <= 4/3):
        raise ValueError("Check the measured field range")
    theta = 2*np.arcsin(np.sqrt(values[1:])/2)
    return theta, b @ (modes[:, 1:]/np.sqrt(values[1:]))


def settings(theta):
    """Cancel the double frequency with three nonnegative weights per mode."""
    if not np.all((.05 <= theta) & (theta <= 1.25)):
        raise ValueError("Use the certified frequencies")
    left = np.floor(pi/(2*theta)).astype(int)
    right = left+1
    w = np.zeros((int(max(right))+1, len(theta)))
    j = np.arange(len(theta))
    w[0] = np.sin(2*theta)
    w[left, j] = -np.sin(2*theta*right)
    w[right, j] = np.sin(2*theta*left)
    w /= w.sum(axis=0)
    if w.min() < -1e-13 or abs((w*np.exp(2j*np.arange(len(w))[:, None]*theta)).sum(axis=0)).max() > 1e-12:
        raise ValueError("Unresolved quadrature angles")
    return w


def variance(theta):
    """Vacuum variance of the signed electric projection."""
    return np.sin(theta/2)**2/(bath.CHI*np.sin(theta))


def field_score(theta, weights, squares):
    """Use one second moment per projected electric report and stop."""
    if np.shape(squares) != weights.shape:
        raise ValueError("Missing or repeated stop")
    return float(np.sum((theta/2)*weights*(squares/variance(theta)-1)))


def matchings(edges):
    groups, used = [], []
    for e, (x, y) in enumerate(edges):
        for row, occupied in zip(groups, used, strict=True):
            if x not in occupied and y not in occupied:
                row.append(e)
                occupied.update([x, y])
                break
        else:
            groups.append([e])
            used.append({x, y})
    if len(groups) > 5:
        raise ValueError("Need another setting")
    return [np.array(group) for group in groups]


def hopping(negative):
    """Probability of one odd exchange in each matching, with zero on empty ports."""
    rates = np.asarray(negative)
    if not np.all((rates >= 0) & (rates <= 1)):
        raise ValueError("Invalid sign frequencies")
    return float(2*bath.G*sum(rates))


def vacuum_signs(trial, data, alpha):
    """Unrestricted calibration column, before the register selects affordable lines."""
    at = trial.reshape(-1, 2)
    m = np.einsum("ij,ij->i", alpha, alpha)
    signs = []
    for group in matchings(data.edges):
        x, y = data.edges[group].T
        arrived = (data.turns[group] @ at[x, :, None])[:, :, 0]
        diagonal = np.linalg.norm(at[x])**2 + np.linalg.norm(at[y])**2
        overlap = np.vdot(at[y], np.exp(-m[group, None]/2)*arrived).real
        signs.append(float((diagonal-2*overlap)/2))
    return signs


def sampling(theta, weights, groups, tolerance=.00005, *, credit=probe.CREDIT, static=0.):
    """Median of independent groups, each estimating the sum over all settings."""
    h, g = credit, bath.G
    first = h+sqrt((6*g+static+3e-12)*h)
    # Triangle bound for the diagonal, pair annihilation and creation terms.
    a = first*np.linalg.norm(weights, axis=1)/2
    b = np.sqrt(a*a+np.max(theta)*h+.5*np.sum((theta*weights)**2, axis=1))
    sigma = [*(first+a+b), *([sqrt(2*g*h)]*groups)]
    if static:
        sigma.append(static/2)
    batches = 25
    copies = sum(ceil(4*s*sum(sigma)/tolerance**2) for s in sigma)
    risk = sum(comb(batches, k)*3**(batches-k) for k in range(13, batches+1))/4**batches
    return dict(stops=len(weights), matchings=groups, tolerance=tolerance, risk=risk,
                accepted_copies=batches*copies)


def pulse_check(chart, theta, vectors, weights):
    """Replay two signed writes in port coordinates. Use no recorded debit."""
    curl, area = pulse.faces(chart)
    field = np.zeros((len(chart.seams), 2))
    for (x, y), values in zip(bath.LINKS, ((3, 3), (3, -3)), strict=True):
        field[chart.index[min(x, y), max(x, y)]] = np.sign(y-x)*np.array(values)
    flux = np.zeros((len(area), 2))
    source = vectors.T @ field
    samples = []
    for _ in weights:
        # A coherent displacement adds just the squared shift to the
        # vacuum second moment, even when its overall sign is hidden.
        samples.append(vectors.T @ field)
        flux -= bath.H*(curl.T @ field)
        field += bath.H*(curl @ (flux/area[:, None]))
    squares = np.array(samples)**2+variance(theta)[None, :, None]
    rows = []
    for j in (0, 1):
        estimate = field_score(theta, weights, squares[:, :, j])
        occupation = bath.CHI*source[:, j]**2/np.sin(theta)
        bill = float(occupation @ theta)
        if abs(estimate-bill) > 1e-10:
            raise ValueError("The fixed stops missed a charged write")
        rows.append(dict(field=estimate, generator=bill, extra=float(2*pi*occupation.sum())))
    return rows


def compare(chart, edges, frequencies):
    theta, vectors = instruments()
    np.testing.assert_allclose(theta, frequencies, atol=1e-12, rtol=0)
    weights = settings(theta)
    return dict(budget=sampling(theta, weights, len(matchings(edges))),
                controls=pulse_check(chart, theta, vectors, weights))
