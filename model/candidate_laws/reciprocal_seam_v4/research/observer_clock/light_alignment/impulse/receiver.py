"""Compare synthetic terminal locations, the signed cuts and independent work."""

from math import ceil, log

import numpy as np
from scipy.sparse import diags, eye
from scipy.sparse.linalg import eigsh, expm_multiply

from ..blank import spectrum
from ..joined import records, threshold
from ..joint_price import bath
from .ruler import RADIUS, SCALE


BIN = 1e-7
RESERVE = 8192


def allowances(credit, rate, floor, tolerance=.15):
    """Uniform errors on the three-axis sum of signed displacements."""
    if not (0 <= floor <= credit <= .218 and 0 <= rate <= bath.G):
        raise ValueError("Check work and time assumptions")
    r, speed = RADIUS, 3*rate*5
    bin_loss = 4*r*r*BIN+(2/3)*(2*speed+r*BIN)*r*BIN
    lost = 2*(speed/(RESERVE-credit))**2
    held = 2*(((credit+6*rate)*r+speed)/RESERVE)**2
    negative = r*r*(credit-floor)**3/3
    shots = ceil(12*r**4*log(200)/tolerance**2)
    return dict(bin_loss=bin_loss, reserve=lost+held, negative=negative,
                per_sign_axis=shots, tolerance=tolerance)


def cuts(points, before, adjoint):
    """Average over all thresholds without sampling. Return the three signed scores."""
    result = []
    for x, image in zip(points.T, adjoint.T, strict=True):
        # The two diagonal probabilities cancel between opposite phases.
        contrast = -4*np.imag(image.conj()*before)
        perm = np.argsort(x)
        lengths = np.diff(np.r_[-RADIUS, x[perm]])
        sums = np.cumsum(contrast[perm][::-1])[::-1]
        result.append(float(lengths @ sums/2))
    return np.array(result)


def current(points, edges, turns, psi, rate, tolerance=.15, seed=None):
    """Address frequencies and odd transported signs. Use all internal components."""
    at = psi.reshape(len(points), -1)
    a, b = edges.T
    sizes = np.sum((points[a]-points[b])**2, axis=1)
    weight = rate*np.bincount(edges.ravel(), np.repeat(sizes, 2), minlength=len(points))
    site_prob = (abs(at)**2).sum(axis=1)
    if abs(site_prob.sum()-1) > 1e-10:
        raise ValueError("Check the charge normalization")
    site_score = float(weight @ site_prob)
    readings = [(weight, site_prob)]
    odd = []
    ranges = [float(np.ptp(weight))]
    for group in records.matchings(edges):
        x, y = a[group], b[group]
        arrived = (turns[group] @ at[x, :, None])[:, :, 0]
        probability = (abs(at[y]-arrived)**2).sum(axis=1)/2
        if probability.sum() > 1+1e-10:
            raise ValueError("Check the output instrument")
        odd.append(float(2*rate*(sizes[group] @ probability)))
        readings.append((-2*rate*sizes[group], probability))
        ranges.append(2*rate*float(max(sizes[group])))
    n = ceil(log(400)*sum(x*x for x in ranges)/(2*tolerance**2))
    result = dict(site=site_score, costs=odd, curvature=site_score-sum(odd), per_setting=n)
    if seed is not None:
        rng = np.random.default_rng(seed)
        bank = []
        for scores, p in readings:
            outcomes = np.r_[p, max(0., 1-p.sum())]
            counts = rng.multinomial(n, outcomes/outcomes.sum())
            bank.append(float(scores @ counts[:-1]/n))
        result.update(scores=bank, estimate=sum(bank))
    return result


def evolve(h, points, psi, split):
    """One exact clock interval in the vacuum sector. Check signs by actual kicks."""
    if not (np.all(np.linalg.norm(points, axis=1) <= RADIUS)
            and abs(np.linalg.norm(psi)-1) < 1e-10):
        raise ValueError("Invalid input to terminal receiver")
    u = -1j*h
    base = expm_multiply(u, psi)
    adjoint = expm_multiply(-u, points*base[:, None])
    signed = cuts(points, psi, adjoint)
    # Literal early and late records for one cut per axis.
    mask = points > split
    commands = np.column_stack([np.where(mask, z, 1)*psi[:, None] for z in (1j, -1j, 1, 1)])
    output = np.abs(expm_multiply(u, commands))**2
    np.testing.assert_allclose(output.sum(axis=0), 1, atol=1e-10, rtol=0)
    means = (np.tile(points, (1, 4))*output).sum(axis=0).reshape(4, 3)
    direct = means[0]-means[1]
    np.testing.assert_allclose(direct, -4*np.imag((adjoint.conj()*mask*psi[:, None]).sum(axis=0)),
                               rtol=0, atol=1e-10)
    np.testing.assert_allclose(means[2]-means[3], 0, atol=1e-12, rtol=0)
    # Separate work comparison on the same initial column.
    xpsi = points*psi[:, None]
    work = 2*(np.vdot(xpsi, h @ xpsi)-np.vdot(xpsi, points*(h @ psi)[:, None])).real
    return dict(cuts=signed.tolist(), one_count=float(signed.sum()),
                literal=direct.tolist(), erased=(means[2]-means[3]).tolist(),
                curvature=float(work))


def stationary(data, site_prices):
    """Keep the original rotations. An inverse transverse write decouples the vacuum."""
    size = len(site_prices)
    a, b = data.edges.T
    links = threshold.blocks(b, a, data.turns, size)
    diagonal = site_prices+bath.G*np.bincount(data.edges.ravel(), minlength=size)
    h = diags(np.repeat(diagonal, 2))-bath.G*(links+links.conj().T)
    _, vectors = eigsh(h, k=1, sigma=.16, v0=np.ones(2*size), tol=1e-11)
    psi = vectors[:, 0]/np.linalg.norm(vectors[:, 0])
    price = float(np.vdot(psi, h @ psi).real)
    residual = float(np.linalg.norm(h @ psi-price*psi))
    error = spectrum.factor_error(h-(price-1e-5)*eye(2*size))
    if not (.16994 < price < .185 and residual < 1e-10 and error < 1e-5):
        raise ValueError("Unresolved lowest control line")
    return h, psi, dict(energy=price, residual=residual, square_error=error)


def control(data, ruler, h, psi, split, park):
    points = ruler.points/SCALE
    test = evolve(h, points.repeat(2, axis=0), psi, points[split])
    signs = current(points, data.edges, data.turns, psi, bath.G, seed=park)
    if abs(signs["curvature"]-test["curvature"]) > 1e-10:
        raise ValueError("Work and odd signs disagree")
    return dict(signs=signs, **test)
