"""Two neutral recoil standards and their response to a graded exposure."""

import argparse
import json
from pathlib import Path

import numpy as np

from model.experiments.joined_seam.replay import KAPPA, LOADS, VACANT, WEAK_UP
from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ...receipts import matches
from ..operational_coarea.star_transport.carrier import A, around
from ..vacuum_release.retarded.dispersion.recoil.band import BASIS, point

OUT = Path(__file__).with_name("readings.json")


def verify_contacts():
    assert KAPPA == 8 and LOADS[WEAK_UP] - LOADS[VACANT] == 1
    for a in (WEAK_UP, VACANT):
        assert CHARGE_THIRDS[a] == 0
        for b in (WEAK_UP, VACANT):
            (idle,) = repair_terms(a, b)
            for term, pair in ((idle, (a, b)), (swap_term(a, b), (b, a))):
                assert (term.left, term.right) == pair
                assert (term.flux, term.amplitude, term.collar) == (0, 1, None)


def home(sites):
    """Unlabelled occupations modulo cell translations."""
    _, x, y = min(sites)
    return tuple(sorted((s, i - x, j - y) for s, i, j in sites))


def exits(sites):
    for a in sites:
        for b in around(a):
            if b not in sites:
                yield a, b, home((set(sites) - {a}) | {b})


def coordinate(v):
    return (point(v) @ BASIS)[0] / 3


def chart(depth, torus=None):
    """Keep every potential term, cutting only hops leaving the relative ball."""

    def canonical(z):
        if torus is None:
            return z
        assert torus >= 5 and torus % 2 and len(z) == 2
        m = torus // 2

        def centre(a, b):
            return (
                (a[0], 0, 0),
                (b[0], (b[1] - a[1] + m) % torus - m, (b[2] - a[2] + m) % torus - m),
            )

        return min(centre(*z), centre(*z[::-1]))

    if depth is None:
        sites = [(A,), ((1, 0, 0),)]
    else:
        sites = [canonical(home((A, v))) for v in around(A)]
        for _ in range(depth):
            sites.extend(
                sorted(
                    {canonical(z) for s in sites for _, _, z in exits(s)} - set(sites)
                )
            )
    index = {s: i for i, s in enumerate(sites)}
    assert len(index) == len(sites)
    occupation, edges = [], []
    for i, s in enumerate(sites):
        x = np.array([coordinate(a) for a in s])
        centre = x.mean()
        occupation.append(x - centre)
        for a, b, target in exits(s):
            shift = (coordinate(b) - coordinate(a)) / len(s)
            arm = (coordinate(a) + coordinate(b)) / 2 - centre
            edges.append((i, index.get(canonical(target), -1), shift, arm))
    if torus:
        assert len(sites) == 2 * torus**2 - 1 and min(j for i, j, dx, arm in edges) >= 0
    return np.array(occupation), edges


def blocks(graph, k, contrast=1.0, odd=1.0):
    """H(k), first two k derivatives, rate and position Fourier blocks 0 -> k."""
    occupation, edges = graph
    n = len(occupation)
    h, current, diamagnetic, rate = np.zeros((4, n, n), dtype=complex)
    for i, j, dx, arm in edges:
        phase = np.exp(1j * k * arm)
        h[i, i] += KAPPA + 0.5
        rate[i, i] += (contrast * KAPPA + odd * 0.5) * phase
        if j < 0:
            continue
        hop = -0.5 * np.exp(1j * k * dx)
        h[i, j] += hop
        current[i, j] += 1j * dx * hop
        diamagnetic[i, j] -= dx**2 * hop
        rate[i, j] -= odd * 0.5 * phase
    for matrix in (h, current, diamagnetic):
        np.testing.assert_allclose(matrix, matrix.conj().T, atol=1e-13)
    return h, current, diamagnetic, rate, np.exp(1j * k * occupation).mean(axis=1)


def recoil(graph):
    h, current, diamagnetic, rate, _ = blocks(graph, 0.0)
    np.testing.assert_array_equal(rate, h)
    levels, states = np.linalg.eigh(h)
    psi = states[:, 0]
    j = states[:, 1:].conj().T @ current @ psi
    curvature = np.vdot(psi, diamagnetic @ psi).real - 2 * np.sum(
        np.abs(j) ** 2 / (levels[1:] - levels[0])
    )
    return levels[0], curvature, psi


def readout(graph, k, time, psi, energy, offset=0.0, *, contrast=1.0, odd=1.0):
    """Twice the post-pulse velocity slope divided by exposure, keeping all bands."""
    h, _, _, rate, pos = blocks(graph, k, contrast, odd)
    levels, modes = np.linalg.eigh(h)
    f = modes.conj().T @ (pos * psi)
    g = modes.conj().T @ (rate @ psi) + offset * graph[0].shape[1] * f
    return -2 * np.sin((levels - energy) * time) @ (f.conj() * g).real / (k**2 * time)


def result(depth):
    graph = chart(depth)
    energy, curvature, psi = recoil(graph)
    paired = depth is not None
    leading = -energy * curvature
    contrast = 32 + 16 * (1 - np.linalg.norm(psi[:3]) ** 2) if paired else 24.0
    return {
        "relative_cut": depth,
        "dimension": len(psi),
        "work": round(float(energy), 9),
        "contrast": round(float(contrast), 8),
        "odd": round(float(energy - contrast), 8),
        "curvature": round(float(curvature), 9),
        "inertia": round(float(1 / curvature), 6),
        "adjacent_probability": round(float(np.linalg.norm(psi[:3]) ** 2), 9)
        if paired
        else None,
        "predicted_slope": round(float(leading), 8),
        "odd_only_384_192": round(
            float(readout(graph, 4 * np.pi / 384, 192, psi, energy, contrast=0.0)), 6
        ),
        "pooled_velocity_slopes": [
            {
                "period": period,
                "exposure": time,
                "slope": round(
                    float(readout(graph, 4 * np.pi / period, time, psi, energy)), 6
                ),
            }
            for period, time in ((96, 8), (192, 48), (384, 192))
        ],
    }


def readings():
    verify_contacts()
    chart_data = chart(10, torus=5)
    energy, _, psi = recoil(chart_data)
    return {
        "charts": [result(depth) for depth in (None, 2, 4, 8)],
        "uncut_5x5": {
            "work": round(float(energy), 9),
            "k": "8 pi/5",
            "exposure": 1.25,
            "slope": round(
                float(readout(chart_data, 8 * np.pi / 5, 1.25, psi, energy)), 9
            ),
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    data = readings()
    if args.verify:
        if not matches(OUT, data):
            raise SystemExit("Recomputed readings differ")
        print("Verified single and pair rate responses.")
    else:
        print(json.dumps(data, indent=2))
