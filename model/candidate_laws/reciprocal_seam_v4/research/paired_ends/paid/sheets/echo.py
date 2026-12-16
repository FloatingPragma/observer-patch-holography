"""What can two sheets infer about the size of a unitary delay model?"""

import numpy as np

from .. import spatial
from . import DIAL, bench, reader

LAGS = 30000
TIMES = np.sort(np.random.default_rng(4077605831).choice(
    np.arange(128, LAGS), 320, replace=False))
STOPS = np.array([32, 48, 64, 68, 72, 80, 110, 122])


def returns(array, rng):
    """Evolve two successive colour matchings in a plane-uniform mode."""
    # The two input columns start on adjacent seats at L.
    u = np.zeros((array.period, 2, 2), dtype=complex)
    u[0] = np.eye(2)
    a, b = (1-1j)/2, (1+1j)/2
    turn = np.array([[a, b], [b, a]])
    twist = np.exp(1j*DIAL)
    local = np.empty((LAGS, 2))
    other = np.empty((LAGS, 2))
    for t in range(LAGS):
        a0, a1 = np.trace(u[0])/2, np.trace(u[array.separation])/2
        local[t] = a0.real, a0.imag
        other[t] = a1.real, a1.imag
        v = turn @ u
        # The second matching pairs even at j with odd at j-1.
        u[1:, 0] = a*v[1:, 0]+b*v[:-1, 1]
        u[0, 0] = a*v[0, 0]+b*twist.conjugate()*v[-1, 1]
        u[:-1, 1] = a*v[:-1, 1]+b*v[1:, 0]
        u[-1, 1] = a*v[-1, 1]+b*twist*v[0, 0]
        u *= 1j
    return dict(local=bench.sample(rng, local), other=bench.sample(rng, other[STOPS]),
                basis=bench.sample(rng, other[TIMES]))


def reconstruct(records):
    """Predict R without a period, separation, colour speed or spin labels."""
    signal = reader.mean(records["local"], (LAGS, 2)) @ [1, 1j]
    remote = reader.mean(records["basis"], (len(TIMES), 2)) @ [1, 1j]

    def gram(lag):
        z = signal[abs(lag)]
        return np.where(lag > 0, z, np.where(lag < 0, z.conj(), 1))

    matrix = gram(TIMES[None, :]-TIMES[:, None])
    sigma, vectors = np.linalg.eigh(matrix)
    eps = np.sqrt(2)*reader.ERROR
    radius = len(TIMES)*eps
    rank = int(np.sum(sigma > radius))
    if sigma[0] < -radius or rank == 0:
        raise reader.Unresolved("No positive lag matrix")
    basis = vectors[:, -rank:]
    targets = gram(STOPS[None, :]-TIMES[:, None])
    coeff = (basis/sigma[-rank:]) @ (basis.conj().T @ targets)
    estimate = remote @ coeff
    residual = 1+np.sum(coeff.conj()*(matrix @ coeff-2*targets), axis=0).real
    length = np.sum(abs(coeff), axis=0)
    upper = residual+eps*(length**2+2*length)+1e-10
    if np.min(upper) < 0:
        raise reader.Unresolved("Incompatible delay extension")
    width = np.sqrt(upper)+eps*(1+length)
    return rank, sigma[-rank], radius, estimate, width


def infer(records, frame):
    rank, smallest, radius, estimate, widths = reconstruct(records)
    cross = reader.mean(records["other"], (len(STOPS), 2))
    difference = abs(estimate-cross @ [1, 1j])
    # Freeze the fitted integer registration. The neutral turn has no free gain.
    d = frame["period"]
    p = (2*np.pi*np.arange(d)+DIAL)/d
    angle = 2*np.arcsin(2*spatial.SLOPE*np.sin((p-np.pi)/2))
    expected = np.cos(np.outer(STOPS, angle)) @ np.exp(1j*p*frame["separation"])/d
    error = np.max(abs(cross-np.column_stack((expected.real, expected.imag))))
    return dict(modes=rank, smallest=float(smallest), radius=radius,
                reconstructed=np.column_stack((estimate.real, estimate.imag)).tolist(),
                widths=widths.tolist(), recovered=bool(np.all(difference <= widths)),
                delay_error=float(max(difference)),
                maximum=float(error), arrival=bool(error < reader.ERROR),
                forecast=np.column_stack((expected.real, expected.imag)).tolist(),
                observed=cross.tolist())
