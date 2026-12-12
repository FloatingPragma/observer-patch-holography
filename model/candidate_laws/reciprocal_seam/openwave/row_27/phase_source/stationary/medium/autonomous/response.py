"""Optical response with one cold, persistent 90-word receiver and the matched source."""

import argparse
import json
from pathlib import Path
import numpy as np

from ..dynamic import compare as prior

g, measure, old = prior.g, prior.measure, prior.old
HERE = Path(__file__).resolve().parent
F = measure.F
S = measure.S
P = 4
ETA = P**4 * np.pi * g.K**2 * (S - 1) / (4 * g.C)
UNIT = old.H * P**2 * ETA / (16 * old.KAPPA * old.GAMMA)
AXES = prior.AXES
PAIRS = [(0, 1), (1, 2), (0, 2)]
POSITIONS = np.array([[x, 0] for x in (42, 48, 55)] + [[24, 24], [30, 30]])


def stationary(h, q, temperature):
    """Retain coherence inside degenerate energy blocks on the full component."""
    e, v = np.linalg.eigh(h)
    p = np.zeros(len(e))
    if temperature == 0:
        p[0] = 1
    else:
        p = np.exp(-(e - e[0]) / temperature)
        p /= p.sum()
    dip = v.T @ (q[:, None] * v)
    gap = e[None, :] - e[:, None]
    change = 2 * dip @ np.diag(p) @ dip - (dip @ dip) * (p[:, None] + p[None, :])
    change[abs(gap) > 1e-8] = 0
    np.testing.assert_allclose(change.trace(), 0, atol=2e-13)
    return gap, dip, np.diag(p), change


def dispersion(gap, dip, rho, nu):
    """Electric susceptibility and its group counterpart for a stationary transfer."""
    coeff = 2 * dip * (rho @ dip - dip @ rho)
    active = gap > 1e-8
    delta = gap[active]
    d = coeff[active] * delta
    assert min(abs(delta - nu)) > 1e-7
    return np.array(
        [
            (d / (delta**2 - nu**2)).sum(),
            (d * (delta**2 + nu**2) / (delta**2 - nu**2) ** 2).sum(),
        ]
    )


def derived(nu):
    a = (1 - 1 / S) / 2
    big, small = (S + 1) / 2, (S - 1) / 2

    def line(x):
        return np.array(
            [x / (x * x - nu * nu), x * (x * x + nu * nu) / (x * x - nu * nu) ** 2]
        )

    cold = 4 * a * ((1 - a) * line(small) - 2 * a * line(big))
    dimer = -line(F) / 2
    return cold, dimer


def spectrum():
    h, _, _, _, sectors = measure.local()
    proj = np.eye(3)[sectors] / np.sqrt(30)
    H = proj.T @ h @ proj
    np.testing.assert_allclose(h @ proj, proj @ H, atol=2e-13)
    eig, V = np.linalg.eigh(H)
    np.testing.assert_allclose(eig, [16.5 - S / 2, 17, 16.5 + S / 2], atol=1e-13)
    gap, Q, ground, change = stationary(h, sectors - 1, 0)
    hot = stationary(h, sectors - 1, 1)[3]
    cold = stationary(h, sectors - 1, 0.1)[3]
    lines = []
    for nu in (0, 0.05, 0.1, 0.2):
        actual = dispersion(gap, Q, change, nu)
        formula, dimer = derived(nu)
        np.testing.assert_allclose(actual, formula, rtol=1e-11)
        lines.append(
            dict(
                frequency=nu,
                carrier_group=actual.tolist(),
                coefficient=(UNIT * actual).tolist(),
                dimer=dimer.tolist(),
                gibbs_1=dispersion(gap, Q, hot, nu).tolist(),
                gibbs_10=dispersion(gap, Q, cold, nu).tolist(),
                baseline=dispersion(gap, Q, ground, nu).tolist(),
            )
        )
    return dict(
        projected=H.tolist(),
        energies=eig.tolist(),
        transitions=((V.T @ np.diag([-1, 0, 1]) @ V) ** 2).tolist(),
        lines=lines,
    )


def crossings(E, sites, table, pos):
    """Minimum-price differences for both neutral receivers, without a rest adjustment."""
    rotated = [sites @ g.U[[j, (j + 1) % 6]] for j in range(6)]
    x = np.array([u for u in rotated]).reshape(-1, 2)
    # Vectorized triangular inverse on the two sublattices.
    y = x + 3 * pos
    r = x[:, None, 0] // 3 - y[None, :, 0] // 3
    s = x[:, None, 1] // 3 - y[None, :, 1] // 3
    i = x[:, None, 0] % 3 - y[None, :, 0] % 3
    p = E[r, s] + E[r + i, s] + E[r, s + i]
    np.testing.assert_allclose(
        p[::19, ::17],
        [[g.potential(E, a, b) for b in y[::17]] for a in x[::19]],
        atol=1e-14,
    )
    return np.einsum("ui,aibj,vj->abuv", table, p.reshape(6, 16, 6, 16), table) / 54


def responses(pos, V, H, T, work):
    """Source derivative of the real one- and two-contact comparison relative to its blank."""
    lag = np.arange(T + 1)
    weights = g.window((T - lag) * g.C / 64)
    result = []
    for u, v in PAIRS:
        z = np.zeros((T + 1, 2, 6, 6), complex)
        for j in range(u, v):
            # Sector 0->1 uses the translated bond; 1->2 the original.
            z += H[: T + 1, :, 1 - j]
        z *= P**2
        assert not z.imag[:15].any()
        active = np.stack([V[:, :, 1:3], V[:, :, 0:2]])
        a = (
            active[..., 0, u]
            - active[..., 1, u]
            + active[..., 0, v]
            - active[..., 1, v]
        ) / 2
        b = (
            active[..., 0, u]
            - active[..., 0, v]
            + active[..., 1, u]
            - active[..., 1, v]
        ) / 2
        alpha = (T - lag)[:, None, None, None] * a
        beta = T * b
        signed = np.sin(z.imag) * (
            np.sinh(z.real) * np.cos(alpha) * np.cos(beta)
            + np.cosh(z.real) * np.sin(alpha) * np.sin(beta)
        )
        result.append(-2 * np.einsum("n,nijb,i->b", weights, signed, work) / 6)
    ratios = np.array(result).T
    R = np.linalg.norm(pos @ g.B)
    N = pos @ g.B / R
    ideal = -ETA * (AXES @ N) ** 2 / R
    return dict(
        pos=pos.tolist(),
        wait=T,
        change=ratios.tolist(),
        ratio=(ratios.mean(axis=0) / ideal.mean() / [1, 1, 4]).tolist(),
    )


def read():
    settings, sites, table = prior.source()
    E, _, _, G = g.grids(1024)
    offsets = np.vstack([np.zeros(2, int), g.U])
    points = np.unique(
        (
            POSITIONS[:, None, None, :]
            + offsets[None, None, :, :]
            - offsets[None, :, None, :]
        ).reshape(-1, 2),
        axis=0,
    )
    _, _, (D, Y) = g.propagate(G, points, max(g.TIMES), single=True)
    index = {tuple(p): i for i, p in enumerate(points)}
    records = []
    for pos in POSITIONS:
        # out[lag, source bond, receiver bond, source axis, receiver axis]
        H = np.empty((len(D), 2, 2, 6, 6), complex)
        for a, x in enumerate(prior.OFFSETS):
            for b, y in enumerate(prior.OFFSETS):
                for i, u in enumerate(x):
                    for j, v in enumerate(y):
                        idx = index[tuple(pos + v - u)]
                        H[:, a, b, i, j] = D[:, idx, i, j] + 1j * Y[:, idx, i, j]
        cross = crossings(E, sites, table, pos)
        records.extend(responses(pos, cross, H, t, settings["bonds"]) for t in g.TIMES)
    return dict(
        source=settings, eta=ETA, unit=UNIT, spectrum=spectrum(), coherences=records
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    results = read()
    if parser.parse_args().verify:
        g.verify(results, json.loads((HERE / "readings.json").read_text()))
        print(
            "Verified remote parity comparisons and the weak-contact electric response."
        )
    else:
        print(json.dumps(results, indent=2, allow_nan=False))
