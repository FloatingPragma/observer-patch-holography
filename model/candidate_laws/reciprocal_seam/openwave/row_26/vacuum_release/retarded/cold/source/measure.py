"""Trace of the dipole kick curvature and a two-contact magnetic shell."""

import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.clock_pair.shield.band import (
    price,
    read as band,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold import (
    ruler,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.release import (
    mesh,
)

HERE = Path(__file__).resolve().parent
F = band.F
AXES = mesh.U @ mesh.B
S = np.sqrt(1 + 2 * F**2)
LENGTH = 4**4 * np.pi * mesh.K**2 / (8 * mesh.C * -np.log(F)) * (1 - 8 / (3 * np.pi))


def local():
    words, _ = price.component()
    h, _, _ = band.operators(words)
    sites, edges, _ = band.k.inventory()
    pos = np.asarray(sites) @ mesh.B / 3
    charges = np.array([price.charges(w) for w in words])
    dipoles = charges @ pos
    band.close(dipoles, charges @ (pos + [19.0, -37.0]))
    dx = dipoles[:, None, :] - dipoles[None, :, :]
    curvature = -h * (dx * dx).sum(axis=-1)
    rev = h * np.cos(np.pi * np.sqrt(3) / 4 * dx[:, :, 1])
    band.close(-3 * curvature / 16, (h - rev) / 2)
    # Independent electric increments on the native contacts.
    contacts = np.zeros((2, len(words), len(words)))
    index = {w: i for i, w in enumerate(words)}
    for i, w in enumerate(words):
        for a, b in edges:
            swap = band.k.swap_term(w[a], w[b])
            if not swap.flux:
                continue
            v = list(w)
            v[a], v[b] = swap.left, swap.right
            if tuple(v) in index:
                edge = [(0, 1), (2, 3)].index((a, b))
                contacts[edge, i, index[tuple(v)]] = -F / 2
    band.close(contacts.sum(axis=0), -3 * curvature / 16)
    return h, rev, curvature, contacts, np.array([band.label(w) for w in words])


def readings():
    h, rev, c, edges, labels = local()
    uniform = np.eye(3)[labels] / np.sqrt(30)
    levels, v = np.linalg.eigh(uniform.T @ h @ uniform)
    band.close(levels, [16.5 - S / 2, 17, 16.5 + S / 2])
    pure = [np.outer(a, a) for a in (uniform @ v).T]
    top = 0.5 + 0.5 / S
    settings = dict(
        low=pure[0],
        middle=pure[1],
        high=pure[2],
        matched=(1 - top) * pure[0] + top * pure[2],
    )
    rows = {}
    for name, rho in settings.items():
        band.close(h @ rho, rho @ h)
        w0, w1, curvature = [float((rho * op).sum()) for op in (h, rev, c)]
        rows[name] = dict(
            work=w0,
            reversed_work=w1,
            curvature=curvature,
            signed_work=(w0 - w1) / 2,
            contact_work=[float((rho * edge).sum()) for edge in edges],
        )
    values, basis = np.linalg.eigh(h)
    lines = []
    for j in np.flatnonzero(np.r_[True, np.diff(values) > 1e-8]):
        block = basis[:, np.abs(values - values[j]) < 1e-8]
        x = np.linalg.eigvalsh(block.T @ edges.sum(axis=0) @ block)
        lines.append(
            dict(energy=values[j], multiplicity=len(x), minimum=x[0], maximum=x[-1])
        )
    return rows, lines


def station(E, G):
    # Bond i starts at face 0. The other starts at U[i+1].
    offsets = np.array([np.zeros_like(mesh.U), np.roll(mesh.U, -1, axis=0)])
    centres = ruler.RADII[:, None, None, None] * mesh.U[0] - offsets
    points = centres.reshape(-1, 2)
    f, _, (D, Y) = mesh.propagate(G, points, 392, single=True)
    a = np.tile(np.arange(6), 2 * len(ruler.RADII))
    b = np.arange(len(points))
    d, y = D[:, b, a], Y[:, b, a]
    one = points[:, None, :] + mesh.U[None, :, :] - mesh.U[a, None, :]
    two = points[:, None, :] + mesh.U[None, :, :]

    def g(p):
        return E[p[..., 0], p[..., 1]]

    proj = (
        g(one)
        - g(two)
        - g(points[:, None, :] - mesh.U[a, None, :])
        + g(points[:, None, :])
    )
    yt = y + np.arange(len(y))[:, None, None] * proj[None] / 108

    def shell(T):
        w = mesh.window((T - np.arange(len(y))) * mesh.C / 64)
        z = np.einsum("n,nij,nij->ij", w, d, yt) * 2 * 4**4 / (-np.log(f))
        z = z.reshape(-1, 2, 6, 6).mean(axis=2)
        tensor = z @ np.linalg.pinv(ruler.fit(AXES)).T
        return [ruler.flux(ruler.RADII, h) for h in tensor.transpose(1, 0, 2)]

    return {str(t): shell(t) for t in (334, 392)}


def data():
    rows, lines = readings()
    E, _, _, G = mesh.grids(1024)
    edges = station(E, G)
    contrasts = {}
    for a, b in [("high", "low"), ("matched", "middle"), ("middle", "low")]:
        delta = np.subtract(rows[a]["contact_work"], rows[b]["contact_work"])
        source = -3 * (rows[a]["curvature"] - rows[b]["curvature"]) / 16
        contrasts[a + "_minus_" + b] = dict(
            work=rows[a]["work"] - rows[b]["work"],
            source=source,
            leading=source * LENGTH,
            finite={t: delta @ x for t, x in edges.items()},
        )
    return dict(
        F=F, length=LENGTH, edges=edges, readings=rows, contrasts=contrasts, lines=lines
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    result = data()
    if parser.parse_args().verify:
        ruler.check(result, json.loads((HERE / "readings.json").read_text()))
        print("Verified dipole scans, projected energies and both shell readings.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
