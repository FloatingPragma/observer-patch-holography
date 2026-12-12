"""Direct balanced arms in a finite mode regulator and tests of the two report rules."""

from collections import defaultdict
from itertools import permutations
import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.history.after import (
    drive as d,
)


def test_full_tree():
    # Include all three irreducible sectors, without colour symmetry.
    words = list(permutations((5, 1, 2)))
    identity = np.eye(6)
    a, b = [
        identity[[words.index(d.swap(w, edge)[0]) for w in words]]
        for edge in [(0, 1), (1, 2)]
    ]
    p, q = (identity - a) / 2, (identity - b) / 2
    z = d.a.Z
    U = (identity + (z - 1) * p) @ (identity + (z.conjugate() - 1) * q)
    mixed = np.zeros((6, 6), complex)
    for X, Y in [(p, identity - q), (identity - p, q)]:
        V = Y @ U @ X
        mixed += V.conj().T @ V
        d.m.band.close(V.conj().T @ X @ V, V.conj().T @ V * 3 / 4)
    d.m.band.close(mixed, (2 * identity - a @ b - b @ a) / 3)
    d.m.band.close(np.trace(mixed), 4)


def modes(side, sites, edges):
    # Resolve every owner bond independently by finding the face on its left.
    v = np.arange(side) * (2j * np.pi / side)
    a, b = np.meshgrid(v, v, indexing="ij")

    def phase(z):
        return np.exp(-a * z[0] - b * z[1])

    lam = sum(abs(1 - phase(u)) ** 2 for u in d.mesh.U[:3])
    lam[0, 0] = 1
    scale = 1 / (6 * side * np.sqrt(lam * np.sqrt(lam * (1 - lam / 36))))
    scale[0, 0] = 0
    out = {}
    for edge in edges:
        i, j = (np.array(sites[x]) for x in edge)
        for u in d.mesh.U:
            if np.any((i + j - 3 * u) % 6):
                continue
            z = (i + j - 3 * u) // 6
            if np.linalg.det([i - 3 * z, j - 3 * z]) > 0:
                out[edge] = scale * (phase(z) - phase(z + u))
    assert len(out) == len(edges)
    return 2 * np.arcsin(np.sqrt(lam) / 6), out


def direct(words, vector, edge, packet, phase, n):
    # Two balanced exposures in parallel, with exchange amplitudes +i and −i.
    tracks = defaultdict(list)

    def price(w):
        return d.m.price.price(d.m.price.charges(w))

    for w, weight in zip(words, vector, strict=True):
        v, kick = d.swap(w, edge)
        delta = float((price(v) - price(w)).subs(d.m.price.Z, d.Z))
        tracks[w].append((np.array([1, 1]) * weight, np.zeros_like(phase)))
        tracks[v].append(
            (
                np.array([1j, -1j]) * weight * np.exp(-1j * n * delta),
                kick * packet[edge] * phase,
            )
        )
    z = np.zeros((2, 2), complex)
    for w, arms in tracks.items():
        v, j = d.swap(w, d.T)
        x, i = d.swap(v, d.S)
        if x not in tracks:
            continue
        kick = i * packet[d.S] + j * packet[d.T]
        keep = (w[1] == d.k.r.LOWER) == (x[1] == d.k.r.LOWER)
        for amp, u in arms:
            a = u + kick
            for bra, b in tracks[x]:
                overlap = np.exp(
                    1j * np.vdot(u, kick).imag
                    - np.vdot(a, a) / 2
                    - np.vdot(b, b) / 2
                    + np.vdot(b, a)
                )
                z[0] += amp * bra.conjugate() * overlap / 2
                if keep:
                    z[1] += amp * bra.conjugate() * overlap / 2
    return -(z[:, 0] - z[:, 1]).real / 3


def test_all_balanced_arms():
    sites, edges, _ = d.k.inventory()
    words, _ = d.m.price.component()
    rows = d.paths()
    theta, packet = modes(12, sites, edges)
    same, shifted = [], []
    vector = np.array([1, -3, 1]) / np.sqrt(330)
    weights = vector[[d.m.band.label(w) for w in words]]
    for n in range(10):
        phase = np.exp(-1j * n * theta)
        same.append(np.vdot(packet[d.S], packet[d.S] * phase))
        shifted.append(np.vdot(packet[d.S], packet[d.C] * phase))
        if n not in (1, 9):
            continue
        actual = sum(direct(words, weights, e, packet, phase, n) for e in edges)
        predicted = d.slopes(rows, np.array(same), np.array(shifted))[:, -1]
        d.m.band.close(actual, 30 * vector @ predicted @ vector)


def test_standing_controls():
    obj = json.loads((d.HERE / "readings.json").read_bytes())
    assert sum(path[-1] for path in obj["paths"]) == 1
    coarse, fine = [obj[key]["windows"] for key in ("coarse", "fine")]
    for t in ("334", "392"):
        x = fine[t]
        assert abs(x["gain"] - coarse[t]["gain"]) < 1e-5
        assert x["gain"] > 0
        contrast = x["contrasts"]["half_minus_middle"]
        assert contrast["ordinary"] < -10
        assert abs(contrast["charge_read"]) < 1e-11
        for v in x["contrasts"].values():
            d.m.band.close(v["charge_read"], x["gain"] * v["D"])
    bounds = d.bounds()
    assert (
        np.pi * np.sqrt(6)
        < 11.35
        < bounds["lower"]
        < bounds["upper"]
        < 15.27
        < 2 * np.pi**2
    )


def test_transverse_pilot():
    sites, edges, _ = d.k.inventory()
    theta, packet = modes(64, sites, edges)
    E, G = d.mesh.grid(64)
    stages = d.kernels(G, 20)
    for kernel, edge, z, p in [
        (stages[0], d.S, 0, 1 / 3),
        (stages[1], d.C, 1, d.Z - 0.5),
    ]:
        torus = 2 * E[0, z] - E[1, z] - E[-1, z]
        for n, value in enumerate(kernel):
            actual = np.vdot(packet[d.S], packet[edge] * np.exp(-1j * n * theta))
            d.m.band.close(value, actual - 1j * n * (p - torus) / 108)


def test_zero_frequency_coefficients():
    for f in (0.83, 0.96051417758778):
        choices = d.choices(f)

        def bracket(rho):
            return rho[1, 1] + rho[2, 2] - rho[0, 2]

        d.m.band.close(bracket(choices["half_minus_middle"]), -0.5)
        d.m.band.close(
            bracket(choices["high_minus_same_address"]),
            -2 / (1 + np.sqrt(1 + 2 * f * f)),
        )
