"""Certify a local message with all charged links and every field mode enabled."""

from math import ceil, factorial, log, sqrt

import numpy as np
from scipy.sparse import diags, eye

from ..blank import spectrum
from ..joined import threshold
from ..joint_price import bath


ORDER = 10
RESERVE = 8192
JUMP = .08334
STATIC = .647


def coupling(data, n, alpha):
    """Bound the squared norm from vacuum to the excited complement at unit rate."""
    vacuum = np.exp(-np.einsum("ij,ij->i", alpha, alpha)/2)
    j, _, e, f, sign = spectrum.stars(n, data.edges)
    inner = np.empty(len(e))
    for start in range(0, len(e), 512):
        sl = slice(start, start+512)
        inner[sl] = np.einsum("ij,ij->i", alpha[e[sl]], alpha[f[sl]])
    overlap = vacuum[e]*vacuum[f]*np.expm1(sign*inner)
    rows = np.bincount(j, abs(overlap), minlength=n)
    return vacuum, float(max(rows))


def projected(data, n, vacuum):
    """Vacuum hopping at unit rate, without the static part."""
    a, b = data.edges.T
    weights = vacuum[:, None, None]*data.turns
    links = threshold.blocks(b, a, weights, n)
    degrees = np.bincount(data.edges.ravel(), minlength=n)
    if not (np.all((1 <= degrees) & (degrees <= 3)) and np.all((0 < vacuum) & (vacuum <= 1))):
        raise ValueError("Check ports and vacuum factors")
    return diags(np.repeat(degrees, 2).astype(float))-links-links.conj().T


def columns(data, matrix):
    """Keep both orientations of each link for powers of the centred generator."""
    a, b = data.edges.T
    shift = matrix-3*eye(matrix.shape[0], format="csr")
    power = eye(matrix.shape[0], format="csr")
    blocks = []
    for _ in range(ORDER):
        power = shift @ power
        forward = np.array([[np.asarray(power[2*b+i, 2*a+j]).ravel()
                             for j in (0, 1)] for i in (0, 1)]).transpose(2, 0, 1)
        # Each power is Hermitian. Conjugate before the complex time coefficient.
        blocks.append(np.concatenate([forward, threshold.adjoint(forward)]))
    return blocks


def errors(rate, coupling2, smallest):
    """Uniform amplitude and probability allowances for a single matched appointment."""
    if not (0 < rate <= bath.G and 0 <= coupling2 and smallest > .00031):
        raise ValueError("Check rate, reached angles or field coupling")
    tail = (3*rate)**(ORDER+1)/factorial(ORDER+1)
    angle = 3*rate*8e-9/smallest
    # Symmetric splitting with the static price on the two outside halves.
    split = 3*rate*JUMP*(JUMP/24+6*rate/12)
    leakage = rate**2*coupling2
    cap = (STATIC+6*rate)/RESERVE
    amplitude = tail+angle+split+leakage/2+cap**2
    return dict(tail=tail, angle=angle, split=split, leakage=leakage,
                omitted=cap, amplitude=amplitude, excited=(sqrt(leakage)+cap)**2)


def visibility(data, blocks, rate, allowances):
    """Signed score at the destination, counting a miss or refusal as zero."""
    move = sum((-1j*rate)**k/factorial(k)*block for k, block in enumerate(blocks, 1))
    frame = np.concatenate([data.turns, threshold.adjoint(data.turns)])
    same = np.einsum("eij,eij->e", frame.conj(), move)/2
    rest = np.linalg.norm(move-same[:, None, None]*frame, axis=(1, 2))/sqrt(2)
    parallel = float(min(abs(same)))
    orthogonal = float(max(rest))
    error = allowances["amplitude"]
    score = max(0., parallel-error)**2-((orthogonal+error)**2+allowances["excited"])/3
    if not score > 0:
        raise ValueError("No uniform direct-message certificate")
    # Randomly select the axis and sign. Separate zero from the lower bound.
    trials = ceil(8*log(200*len(same))/score**2)
    return dict(rate=rate, aligned=parallel, orthogonal=orthogonal, score=score,
                trials_per_direction=trials, directions=len(same), error=allowances)


def all_links(data, n, alpha):
    vacuum, strength = coupling(data, n, alpha)
    blocks = columns(data, projected(data, n, vacuum))
    return [visibility(data, blocks, g, errors(g, strength, data.smallest))
            for g in (bath.G, bath.G/2)]
