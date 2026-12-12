"""Compare the identical charge endpoints by both routes around one hexagon."""

import argparse
from pathlib import Path
import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.dynamic import (
    compare as comp,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold import (
    ruler,
)

g = comp.g
HERE = Path(__file__).resolve().parent
RADII = np.array([42, 48, 55])
WAITS = [334, 392]
Q = 4
MID = g.U @ g.B
CORNERS = g.V @ g.B / 3
SHORT = np.eye(6) + np.roll(np.eye(6), 1, axis=1)
LONG = SHORT - 1
STEPS = np.stack([SHORT, LONG])
# Order of source sectors at the active contacts, from the direction of the lower.
MOVE = np.array([[1, 2], [0, 1]])


def prices(E, point, charge, sites, table):
    support = np.vstack([g.V, (g.V + 9 * g.U)[[0, 2, 4]]]) + 3 * point
    neutral = np.ones(3) if charge == -3 else np.array([-3, 1, 1])
    words = np.column_stack([charge * np.eye(6), np.tile(neutral, (6, 1))])
    np.testing.assert_allclose(words.sum(axis=1), 0)

    def rotated(a):
        xy = sites @ g.U[[a, (a + 1) % 6]]
        kernel = np.array([[g.potential(E, x, y) for y in support] for x in xy])
        return table @ kernel @ words.T / 54

    # order, orientation, corner. Remove the isolated prices on copies.
    raw = np.array([rotated(a) for a in range(6)]).transpose(1, 0, 2)
    first = np.roll(raw, 1, axis=-1)
    second = np.roll(raw, -1, axis=-1)
    src = (first + second) / 2
    det = first - second
    return src[MOVE[:, 0]] - src[MOVE[:, 1]], det[MOVE].mean(axis=1), det


def compensated(fields, both=True):
    alpha, beta, det = fields
    b = beta.mean(axis=0)
    a = alpha.mean(axis=-1, keepdims=True) if both else 0
    return alpha - a, beta - b, det - b


def local_moments(G, p):
    # Displacement overlap on an arbitrary path, including its curl.
    face = np.vstack([np.zeros(2, int), g.U])
    delta = face[:, None, :] - face[None, :, :]
    V = G[tuple(delta.T)]
    Gram = V[1:, 1:] - V[1:, :1] - V[:1, 1:] + V[0, 0]
    var = np.einsum("dij,jk,dik->di", STEPS, Gram, STEPS)
    np.testing.assert_allclose(var, var[:, :1] + np.zeros_like(var), atol=1e-13)
    return np.exp(-p * p * var[:, 0] / 2)


def coefficients(p, F, work, R):
    strength = work * (Q * p) ** 2 * np.pi * g.K**2 / (4 * g.C)
    x = MID[:, 0]
    m = 0.5 - 0.75 * x**2
    gradient = m - m.mean()
    shifts = SHORT @ x
    basis = np.array([SHORT @ m, LONG @ m, SHORT @ gradient])
    predicted = -strength / R * (shifts**2 + 2 * shifts * basis / R)
    # A lower-source copy with a symmetric charge kick on opening.
    phase = x + gradient / R
    knots = np.cumsum(phase)
    np.testing.assert_allclose(knots - np.roll(knots, 1), phase, atol=1e-14)
    kick = np.sqrt(2 * strength / R) * knots
    attenuation = -((np.roll(kick, -1) - np.roll(kick, 1)) ** 2) / 2
    ai = F[0] * strength / (32 * R**2)
    return strength, predicted, ai, kick, attenuation


def trial(raw, T, p, R, F, fields, settings):
    alpha, beta, det = fields
    # Each orientation has the same two positive contributions to the work.
    work = settings["work"]
    lag = np.arange(T + 1)
    s = T - lag
    weight = g.window(s * g.C / 64)
    z = -4 * p * np.einsum("tabk,djk->tdabj", raw[: T + 1], STEPS)
    a = s[:, None, None, None] * alpha
    b = T * beta
    kernel = np.sin(z.imag) * (
        np.sinh(z.real) * np.cos(a[:, None]) * np.cos(b)
        + np.cosh(z.real) * np.sin(a[:, None]) * np.sin(b)
    )
    shift = -2 * np.einsum("t,tdabj,a->dj", weight, kernel, settings["bonds"]) / 6
    h = comp.measure.S
    opening = np.array([(h + 1) / (4 * h), (h - 1) / (2 * h), (h + 1) / (4 * h)])
    blank = opening @ np.cos(T * det).mean(axis=1)
    vis = blank[None] * F[:, None]
    # Isolated calibration fixes the direction of the real quadrature.
    relative = shift / blank
    change = shift * F[:, None]
    strength, predicted, expected, kick, attenuation = coefficients(p, F, work, R)
    radial = CORNERS[:, 0]
    landing = (2 * change[0] - np.roll(change[0], -1) - np.roll(change[0], 1)) / 12
    direct = -landing @ CORNERS
    route = relative[0] - relative[1]
    decoded = -F[0] * (route @ CORNERS) / 144
    kick_accel = -(vis[0] * attenuation) @ radial / 12
    contrast = relative[0] - attenuation
    return dict(
        radius=int(R),
        time=T,
        charge=p,
        expected=expected,
        site_kick=kick.tolist(),
        projection=radial.tolist(),
        visibility=vis.tolist(),
        change=change.tolist(),
        landing=landing.tolist(),
        normalized=relative.tolist(),
        difference=route.tolist(),
        theory=predicted.tolist(),
        attenuation=attenuation.tolist(),
        reading=direct.tolist(),
        decoded=decoded.tolist(),
        kick_inward=kick_accel,
        corrected=-(vis[0] * contrast) @ radial / 12,
        apparent=direct[0] / expected,
        inferred=decoded[0] / expected,
        route_error=max(abs((route - (predicted[0] - predicted[1])) * R**2 / strength)),
        charge_divided=decoded[0] / (p**2 * F[0]),
    )


def collect(E, G, steps=392):
    settings, sites, table = comp.source()
    pts = RADII[:, None] * g.U[0]
    offsets = np.stack([np.zeros_like(g.U), np.roll(g.U, -1, axis=0)])
    centres = pts[:, None, None, :] - offsets
    f, _, (D, Y) = g.propagate(G, centres.reshape(-1, 2), steps, single=True)
    H = (D + 1j * Y).reshape(steps + 1, len(pts), 2, 6, 6, 6)
    H = np.diagonal(H, axis1=3, axis2=4).swapaxes(-1, -2)
    out = []
    for p in (-3, 1):
        F = local_moments(G, p)
        np.testing.assert_allclose(F[0], f ** (3 * p**2 / 16), rtol=1e-11)
        for i, R in enumerate(RADII):
            fields = prices(E, pts[i], p, sites, table)
            for T in WAITS:

                def run(phases):
                    return trial(H[:, i], T, p, R, F, phases, settings)

                row = run(compensated(fields))
                row["raw"] = run(fields)
                row["launch_only"] = run(compensated(fields, False))
                out.append(row)
    return out


def data():
    E, _, coarse, fine = g.grids(1024)
    return dict(fine=collect(E, fine), coarse=collect(E, coarse))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    obj = data()
    if parser.parse_args().verify:
        ruler.check(obj, json.loads((HERE / "readings.json").read_text()))
        print("Verified both routes, held releases, and site-phase control.")
    else:
        print(json.dumps(obj, indent=2, allow_nan=False))
