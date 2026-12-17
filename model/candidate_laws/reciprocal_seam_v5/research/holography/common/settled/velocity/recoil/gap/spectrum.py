"""Finite frequencies from charged parking probabilities alone."""

from math import asin, hypot, pi

from flint import acb, arb
import numpy as np
from scipy.linalg import eigh, eig, toeplitz


def phasors(counts, n):
    if counts.ndim != 2 or counts.shape[1] != 4 or np.any((counts < 0) | (counts > n)):
        raise ValueError("Invalid park counts.")
    radius = (arb(20)/n).sqrt() + arb("7e-11")

    def hits(row):
        return [arb(int(i))/n + arb(0, radius) for i in row]

    a, b, c, d = hits(counts[0])
    cosine = (d-c+b-a)/(2*(c-b))
    if not abs(cosine) < .2:
        raise ValueError("Delay calibration lost quadrature.")
    sine = (1-cosine**2).sqrt()

    def line(row):
        a, b, c, d = hits(row)
        if not (d-c+b-a).overlaps(2*cosine*(c-b)):
            raise ValueError("Fourth delay contradicts the calibrated fringe.")
        mean = (a+c-2*cosine*b)/(2-2*cosine)
        x = a-mean
        return acb(x, (b-mean-cosine*x)/sine)

    scale = line(counts[0])
    if not abs(scale) > .4 or 0 not in line(counts[-1]):
        raise ValueError("Missing contrast or the intermediate copy retained coherence.")
    z = [acb(1)] + [line(row)/scale for row in counts[1:-1]]
    values = np.array([complex(x.mid()) for x in z])
    error = max(hypot(float(x.real.rad()), float(x.imag.rad())) for x in z)
    return values, error+1e-14


def recover(values, error, n, shifts):
    """Enclose n distinct atoms from positive moments of rank at most n."""
    size = len(values)-max(shifts)
    if size < n or min(shifts) != 1 or any(b <= a for a, b in zip(shifts, shifts[1:])):
        raise ValueError("Insufficient stops.")
    tolerance = 1e-10

    def gram(j):
        col = np.arange(j, j-size, -1)
        return toeplitz(np.where(col >= 0, values[abs(col)], values[abs(col)].conj()),
                        values[j:j+size])/size

    raw = gram(0)
    _, basis = eigh(raw, subset_by_index=[size-n, size-1])
    if np.linalg.norm(basis.conj().T @ basis - np.eye(n)) > tolerance:
        raise ValueError("Ill-conditioned moment basis.")

    def project(h):
        return basis.conj().T @ h @ basis

    g = project(raw)
    width = error*(1+tolerance) + tolerance
    # Certify a lower Gram bound with an explicit approximate diagonalization.
    d, w = np.linalg.eigh(g)
    defect = np.linalg.norm((w*d) @ w.conj().T - g)
    orth = np.linalg.norm(w.conj().T @ w - np.eye(n))
    low = d[0]*(1-orth) - defect - width
    if not low > 0 or not orth < .1:
        raise ValueError("The moments do not resolve every line.")
    h = [project(gram(j)) for j in shifts]
    roots, vectors = eig(h[0], g)
    angles = np.angle(roots)
    z = np.exp(1j*angles)
    vectors /= np.linalg.norm(vectors, axis=0)
    power = np.sum(vectors.conj()*(g @ vectors), axis=0).real - width
    if not np.all(power > 0):
        raise ValueError("The eigenvector has no resolved weight.")
    r = np.stack([np.linalg.norm((a @ vectors)-(g @ vectors)*z**j, axis=0)
                  for j, a in zip(shifts, h, strict=True)])
    delta = np.linalg.norm(r+2*width, axis=0)/np.sqrt(low*power)
    if not np.all(delta < 1):
        raise ValueError("Unresolved frequency.")
    arc = np.array([2*asin(float(x)/2) for x in delta])
    for i, j in zip(shifts, shifts[1:]):
        if not np.all(arc*(1+j/i) < 2*pi):
            raise ValueError("Frequency alias.")
    err = arc/max(shifts)
    order = np.argsort(angles)
    points, bands = angles[order], err[order]
    if not np.all(np.diff(np.r_[points, points[0]+2*pi]) > bands+np.roll(bands, -1)):
        raise ValueError("Moment bounds do not separate the lines.")
    return points, bands
