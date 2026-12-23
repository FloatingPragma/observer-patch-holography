"""Test all fixed measure-and-prepare operations after a negative sign."""

from math import log, sqrt
import numpy as np


def positive_trace(x, trace=4):
    """Euclidean projection onto positive matrices of the specified trace."""
    eig, v = np.linalg.eigh((x + x.conj().T) / 2)
    values = eig[::-1]
    shift = (np.cumsum(values) - trace) / np.arange(1, len(eig) + 1)
    cutoff = shift[np.flatnonzero(values > shift)[-1]]
    return (v * np.maximum(eig - cutoff, 0)) @ v.conj().T


def weights(inputs, q, p):
    """p comes from settings and first signs. No later signs enter."""
    # The first and fourth components obey w3 = -i^parity w0.
    v = inputs[:, [0, 1, 2, 4]].copy()
    v[:, 0] *= sqrt(2)
    np.testing.assert_allclose(np.linalg.norm(v, axis=1), 1.0, rtol=0, atol=1e-10)
    r = v[:, :, None] * v[:, None, :].conj()
    e = q[:, :, None] * q[:, None, :].conj() - np.eye(5) / 5
    # After input partial transpose the observable is r tensor e.
    a = np.einsum("ijk,ilm->ijlkm", r, e).reshape(len(v), 400)
    # Row i conjugated acts as Tr(A_i X) on Hermitian X in row-major order.
    gram = a.T @ a.conj()
    target = a.T @ (p - 0.2)
    lipschitz = np.linalg.eigvalsh(gram)[-1]
    if not lipschitz > 0:
        raise ValueError("no response")
    x = z = np.eye(20) / 5
    for j in range(160):
        delta = (gram @ z.ravel() - target).reshape(20, 20)
        new = positive_trace(z - delta / lipschitz)
        z = new + j / (j + 3) * (new - x)
        x = new
    w = p - 0.2 - (a.conj() @ x.ravel()).real
    # This certificate applies to any w, including a suboptimal iterate.
    witness = (a.T @ w).reshape(20, 20)
    top = np.linalg.eigvalsh((witness + witness.conj().T) / 2)[-1]
    return w, 0.2 * w.sum() + 4 * top


def bound(words, q, p, y, parity):
    w = np.zeros(len(y))
    upper = 0.0
    for part in (0, 1):
        sel = parity == part
        if not sel.any():
            continue
        w[sel], cap = weights(words[sel], q[sel], p[sel])
        upper += cap
    return dict(
        n=len(y),
        upper=float(upper),
        projected=float(w @ p),
        observed=float(w @ y),
        allowance=sqrt(log(2000) * (w @ w) / 2) + 1e-7,
    )


def internal(coeff, y, parity, mode):
    """Cancel any common complex gain on the inter-block terms by parity."""
    a, b, c = coeff.T
    rate = np.pi / 2 if mode == "spindle" else 0.0
    u = b * np.exp(-1j * rate / 3)
    w = 2 * ((a + u).conj() * (-1j * rate * u)).real
    nuisance = np.column_stack([a.conj() * c, b.conj() * c])
    design = np.column_stack([nuisance.real, nuisance.imag])
    leak = 0.0
    for label in (0, 1):
        sel = parity == label
        m = design[sel]
        w[sel] -= m @ np.linalg.lstsq(m, w[sel], rcond=1e-11)[0]
        leak += 2 * np.sum(abs(w[sel] @ nuisance[sel]))
    observed = float(w @ y)
    base = w @ (abs(a) ** 2 + abs(b) ** 2 + abs(c) ** 2)
    tilt = 2 * (w @ (a.conj() * b))
    tol = sqrt(log(2000) * (w @ w) / 2) + leak + 1e-7
    n = 100000
    top = sqrt(0.5)
    times = top * (np.arange(n) + 0.5) / n
    pred = base + (tilt * np.exp(-1j * rate * times)).real
    keep = abs(pred - observed) <= tol + rate * abs(tilt) * top / (2 * n)
    edges = np.flatnonzero(np.diff(np.r_[False, keep, False].astype(int)))
    return dict(
        n=len(y),
        observed=observed,
        allowance=tol,
        leak=leak,
        predicted=float(base + (tilt * np.exp(-1j * rate / 3)).real),
        retained=(edges.reshape(-1, 2) * top / n).tolist(),
    )
