"""Bound the support of a panel of conditional Spindle sign probabilities."""
from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize


@dataclass
class Band:
    """One common doublet phase for equal age and number of legs."""
    rows: np.ndarray
    power: np.ndarray
    cross: np.ndarray

    @classmethod
    def from_amplitudes(cls, rows, triplet, doublet):
        # Zero-pad in both variables before taking the autocorrelation.
        size = tuple(2*k-1 for k in triplet.shape[1:])
        grid = np.fft.fft2(triplet, s=size, axes=(1, 2))
        power = np.fft.ifft2(abs(grid)**2, axes=(1, 2))
        power[:, 0, 0] += abs(doublet)**2
        cross = 2*triplet*doublet[:, None, None].conj()
        return cls(rows, np.fft.fftshift(power, axes=(1, 2)), cross)

    def probability(self, x, y, phase):
        a, b = self.cross.shape[1:]
        u = np.exp(-1j*x*np.arange(1-a, a))
        v = np.exp(-1j*y*np.arange(1-b, b))
        z = u[a-1:] @ self.cross @ v[b-1:]
        return (u @ self.power @ v + np.exp(1j*phase)*z).real


def polynomial(bands, weights):
    """First layer for powers, then one cross term per independent phase."""
    nx = max(b.cross.shape[1] for b in bands)-1
    ny = max(b.cross.shape[2] for b in bands)-1
    out = np.zeros((len(bands)+1, 2*nx+1, 2*ny+1), complex)
    for k, band in enumerate(bands, 1):
        m, n = band.cross.shape[1:]
        w = weights[band.rows]
        out[0, nx+1-m:nx+m, ny+1-n:ny+n] += np.einsum("i,ijk->jk", w, band.power)
        out[k, nx:nx+m, ny:ny+n] = np.einsum("i,ijk->jk", w, band.cross)
    return out


def evaluate(poly, x, y):
    i, j = np.array(poly.shape[1:])//2
    u = np.exp(-1j*x*np.arange(-i, i+1))
    v = np.exp(-1j*y*np.arange(-j, j+1))
    return u @ poly @ v


def grid(poly, nx, ny):
    """Maximize all doublet phases at each grid corner."""
    a, b = np.array(poly.shape[1:])//2
    if 2*a >= nx or 2*b >= ny:
        raise ValueError("short transform")
    # The array origin differs from the constant term. Only the power
    # needs its phase restored because the cross terms enter in modulus.
    phase = a*np.arange(nx)[:, None]/nx + b*np.arange(ny)[None, :]/ny
    tab = (np.fft.fft2(poly[0], s=(nx, ny))*np.exp(2j*np.pi*phase)).real.copy()
    for block in poly[1:]:
        tab += abs(np.fft.fft2(block, s=(nx, ny)))
    return tab


def upper(poly, nx=1024, ny=256):
    """Interpolate at fixed doublet phases before maximizing over them."""
    a, b = np.array(poly.shape[1:])//2
    loss = (np.arange(-a, a+1)[:, None]/nx)**2+(np.arange(-b, b+1)/ny)**2
    error = np.pi**2/2*np.sum(abs(poly)*loss)
    return float(grid(poly, nx, ny).max()), float(error)


def competitor(bands, w):
    """Find a useful comparison point. Only upper() certifies the score."""
    poly = polynomial(bands, w)
    tab = grid(poly, 512, 128)
    start = 2*np.pi*np.array(np.unravel_index(tab.argmax(), tab.shape))/tab.shape

    def objective(t):
        values = evaluate(poly, *t)
        return -(values[0].real+abs(values[1:]).sum())

    result = minimize(objective, start, method="Nelder-Mead",
                      options=dict(xatol=1.e-9, fatol=1.e-9))
    angles = -np.angle(evaluate(poly, *result.x)[1:])
    alt = np.empty_like(w)
    for band, angle in zip(bands, angles, strict=True):
        alt[band.rows] = band.probability(*result.x, angle)
    if not abs(w @ alt+result.fun) < 1.e-6:
        raise ArithmeticError("different sign expansion")
    return alt


def comparison(bands, p, steps=25):
    """Reduce expected log loss against the opening forecast. Never read a sign."""
    points = np.full((len(p), 1), .5)
    mass = np.ones(1)

    def objective(m):
        r = np.clip(points @ m, 1.e-12, 1-1.e-12)
        value = -p @ np.log(r)-(1-p) @ np.log1p(-r)
        return value, points.T @ ((r-p)/(r*(1-r)))

    for _ in range(steps):
        q = np.clip(points @ mass, 1.e-8, 1-1.e-8)
        w = (p-q)/(q*(1-q))
        alt = competitor(bands, w)
        if w @ (alt-q) < .001:
            break
        points = np.column_stack([points, alt])
        fit = minimize(objective, np.r_[mass, 0.], jac=True, method="SLSQP",
                       bounds=[(0, 1)]*points.shape[1], options=dict(ftol=1.e-10),
                       constraints=[dict(type="eq", fun=lambda m: m.sum()-1,
                                         jac=lambda m: np.ones_like(m))])
        mass = np.clip(fit.x, 0., 1.)
        if not mass.sum() > 0:
            raise ArithmeticError("empty comparison")
        mass /= mass.sum()
    return np.clip(points @ mass, 1.e-8, 1-1.e-8)
