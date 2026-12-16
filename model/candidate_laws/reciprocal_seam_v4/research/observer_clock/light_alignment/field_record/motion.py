"""Resolve the price content of the same three-count charge releases."""

import numpy as np
from scipy.sparse import bmat, diags, eye
from scipy.sparse.linalg import eigsh, expm_multiply, splu

from ..energy_ports import control
from ..impulse import receiver
from . import velocity


WIDTH = .05
STOPS = (0, 1, 2, 8)


def inertia(h, cut):
    """Count the negative pivots of an unpivoted Hermitian factorization."""
    lu = splu((h-cut*eye(h.shape[0])).tocsc(), permc_spec="MMD_AT_PLUS_A",
              diag_pivot_thresh=0, options={"SymmetricMode": True, "Equil": False})
    diag = lu.U.diagonal()
    if (not np.array_equal(lu.perm_c, lu.perm_r) or min(abs(diag)) < 1e-6
            or max(abs(diag.imag)) > 1e-6):
        raise ValueError("Check spectral cut")
    factor = lu.L.tocsr()[lu.perm_c, :]
    delta = factor @ diags(diag.real) @ factor.conj().T-(h-cut*eye(h.shape[0]))
    if abs(delta).sum(axis=1).max() > 1e-6:
        raise ValueError("Inertia residual exceeds the gap allowance")
    return int(sum(diag.real < 0))


def bands(h, energy):
    """Check all columns below the cut and one withheld line above it."""
    cut = energy+WIDTH
    k = inertia(h, cut-1e-5)
    if k != inertia(h, cut+1e-5) or k < 1:
        raise ValueError("Unresolved field price bin")
    _, vectors = eigsh(h, k=k+1, sigma=energy-.001, v0=np.ones(h.shape[0]), tol=1e-11)
    u, _ = np.linalg.qr(vectors)
    prices, rotation = np.linalg.eigh(u.conj().T @ (h @ u))
    basis = u @ rotation
    residual = float(np.linalg.norm(h @ basis-basis*prices))
    if not (abs(prices[0]-energy) < 1e-9 and prices[k-1] < cut < prices[k]
            and residual < 1e-9):
        raise ValueError("Price projector and pivot count disagree")
    return basis[:, :k], dict(count=k, low=float(prices[k-1]), high=float(prices[k]),
                              bottom=float(prices[0]), residual=residual)


def launch(data, held, psi):
    j = control.rows(data, held)
    drive = bmat([[None, j.conj().T], [j, None]], format="csr")
    n = len(psi)
    marks = expm_multiply(-3j*drive, np.r_[psi, np.zeros(j.shape[0])])[n:]

    def kick(x):
        phase = control.commands(x, data.edges)["midpoint"]
        tagged = np.column_stack((marks[:, None]*phase, marks))
        return expm_multiply(3j*drive, np.vstack((np.zeros((n, 7)), tagged)))[:n]

    return kick


def report(h, energy, x, basis, delivered):
    """Every weight includes the transfer flag and successful return."""
    low = basis @ (basis.conj().T @ delivered)
    high = delivered-low
    both = np.hstack((low, high))
    action = h @ both-energy*both

    def shares(value):
        left, right = np.split(value, 2)
        return (left[:6]/(left[:6]+right[:6])).tolist()

    weights = (abs(both)**2).sum(axis=0)
    gains = np.einsum("ij,ij->j", both.conj(), action).real
    square = (abs(action)**2).sum(axis=0)
    if min(gains[:6]) <= 0 or np.linalg.norm(high[:, -1]) > 1e-8:
        raise ValueError("Check signs or blank")
    measured = []
    for stop in STOPS:
        moving = expm_multiply(-1j*stop*h, both) if stop else both
        a, b = np.hsplit(moving, 2)
        if stop in (1, 8):
            direct = expm_multiply(-1j*stop*h, delivered)
            np.testing.assert_allclose(a+b, direct, atol=1e-12, rtol=0)
        obs = x.repeat(2, axis=0)
        pos = np.array([(abs(z.T)**2) @ obs for z in (a, b, a+b)])
        # Plus or minus on the upper group erases just the cross record in the mean.
        other = abs((a-b).T)**2 @ obs
        np.testing.assert_allclose(pos[0]+pos[1], (other+pos[2])/2, atol=1e-11, rtol=0)
        measured.append(pos)
    first, second, last = (np.array(measured)[1:]-measured[0])
    if np.linalg.norm(last[:, -1]) > 1e-8:
        raise ValueError("Zero setting drifts")

    def split(delta):
        a, b, total = delta[:, :6]
        mixed = total-a-b
        # Signed fractions along the observed vector. Also bound transverse cancellation.
        length = np.linalg.norm(total, axis=1)
        if min(length) <= 1e-12:
            raise ValueError("No direction for comparison")
        return dict(total=length.tolist(),
                    along=[(np.sum(c*total, axis=1)/length**2).tolist() for c in (a, b, mixed)],
                    relative=[(np.linalg.norm(c, axis=1)/length).tolist() for c in (a, b, mixed)])

    a, b = first[0, :6], last[0, :6]
    weight = weights[:6]
    return dict(probability=shares(weights), work=shares(gains), second_moment=shares(square),
                first=split(first), bend=split(second-2*first), eight=split(last),
                low_step=(np.linalg.norm(a, axis=1)/weight).tolist(),
                low_error=(np.linalg.norm(b-8*a, axis=1)/(8*np.linalg.norm(a, axis=1))).tolist(),
                counts=weight.tolist(), high_counts=weights[7:13].tolist())


def compare(data, held, charts):
    h, psi, stationary = receiver.stationary(data, held)
    price = stationary["energy"]
    basis, spectrum = bands(h, price)
    kick = launch(data, held, psi)
    out = dict(spectrum=spectrum)
    for name, points in charts.items():
        x = control.coordinates(points, data.edges)
        released = kick(x)
        out[name] = report(h, price, x, basis, released)
        inv, full, low = velocity.columns(h, basis, released, x)
        out[name]["velocity"] = {
            mode: velocity.fit(velocity.observations(inv, steps))
            for mode, steps in (("full", full), ("low", low))
        }
    return out
