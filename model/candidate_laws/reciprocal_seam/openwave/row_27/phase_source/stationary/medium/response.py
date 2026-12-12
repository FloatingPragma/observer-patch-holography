"""Routed susceptibility of a dilute neutral medium driven by a retarded source."""

import argparse
import json
from pathlib import Path
import numpy as np

from model.candidate_laws.reciprocal_seam.electric import swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.groups import (
    matched,
    release as g,
)

HERE = Path(__file__).resolve().parent
P = -4
KAPPA = 18
H = 1 / 3
GAMMA = 1.5
FRONT = np.pi * g.K**2 / (8 * g.C)
LOOP = 3 * GAMMA**2 * FRONT / 4


def tour(sign, reverse=False):
    """Seven owners. The outward contact is edge six, from owner zero to six."""
    face = [(j, (j + 1) % 6) for j in range(6)]
    edges = face + [(0, 6)]
    start = [1, 4, 4, 4, 4, 4, 5]
    if reverse:
        start[0], start[6] = start[6], start[0]
    word = start.copy()
    field = np.zeros(7, int)
    path = list(range(6)) if sign > 0 else list(range(5, -1, -1)) if sign < 0 else []
    for i in path + [6] + path[::-1]:
        a, b = edges[i]
        step = swap_term(word[a], word[b], int(field[i]))
        word[a], word[b] = step.left, step.right
        field[i] = step.flux
    assert word == [start[-1], *start[1:-1], start[0]]
    return field


def illumination(slopes, L, k=0.3):
    """Two quadratures on seven faces, then correlate the emitted field with the input."""
    gates = np.stack([tour(sign) for sign in (0, 1, -1)])
    weights = np.array([2 * L, -1, -1])
    directions = g.U @ g.B
    readings = []
    for a in np.arange(6) * np.pi / 6:
        wave = np.exp(1j * k * (directions @ [np.cos(a), np.sin(a)]))
        # E integrated to the appointment. The six preceding faces carry signed loops.
        inside = 1 - wave
        outward = np.roll(wave, -1) - wave
        scale = abs(inside.sum()) ** 2
        total = 0.0
        for q, y in ((inside.real, outward.real), (inside.imag, outward.imag)):
            for signals, r in zip(slopes, y, strict=True):
                pilot = np.append(q, r)
                angles = -gates @ pilot / KAPPA
                # Half of a real swap visibility is the real two-word coherence.
                emitted = (weights * signals * angles / 2) @ gates
                total += pilot @ emitted / 6
        readings.append(total / (2 * H * scale))
    return readings


def cell(j):
    """First site inside, second outside, the compensating colours on opposite sides."""
    a = g.V[j]
    v = 6 * (g.U[j] - g.U[(j + 1) % 6])
    return np.array([a, 2 * a, a + v, 2 * a - v])


def residuals(E, delta, charges):
    """Outside exchange detunings from the owner inverse Laplacian."""
    words = np.array([[-3, 1, 1, 1], [1, -3, 1, 1]])
    owners = np.array([cell(j) for j in range(6)])
    potentials = np.array(
        [
            [[g.potential(E, x, y + 3 * d) for y in owners.reshape(-1, 2)] for x in g.V]
            for d in delta
        ]
    ).reshape(len(delta), 6, 6, 4)
    cross = charges[:, None, None, None] * (potentials @ words.T) / 54
    alpha = (np.roll(cross, 1, axis=1) - cross).mean(axis=-1)
    jump = cross[..., 0] - cross[..., 1]
    return alpha, jump


def angles(alpha, jump, T):
    n = np.arange(T + 1)
    phase = (T - n)[:, None, None, None] * alpha
    means = np.exp(1j * T * jump).mean(axis=1)
    rest = np.stack(
        [np.delete(means, i, axis=0).prod(axis=0) for i in range(len(means))]
    )
    beta = np.exp(1j * T * (jump + np.roll(jump, 1, axis=1)) / 2) * rest[:, None, :]
    w = g.window((T - n) * g.C / (2 * g.BASE))[:, None, None, None]
    return w * np.cos(phase) * beta.real, w * np.sin(phase) * beta.imag


def kernel(z, even, odd):
    return (
        np.sum(
            np.sin(z.imag) * (np.sinh(z.real) * even + np.cosh(z.real) * odd),
            axis=(0, 2),
        )
        / 3
    )


def read(E, F, L, kernels, source, pos, T):
    copies = len(source) // 4
    charges = np.tile(g.Q, copies)
    delta = pos - source
    indices, D, Y = kernels
    idx = [indices[tuple(d)] for d in delta]
    u = (D[: T + 1, idx] + 1j * Y[: T + 1, idx]) * charges[None, :, None, None]
    assert not np.any(u.imag[: int(np.linalg.norm(delta @ g.B, axis=-1).min() / 2)])
    loop = u.sum(axis=-1, keepdims=True)
    edge = u - np.roll(u, -1, axis=-1)
    even, odd = angles(*residuals(E, delta, charges), T)
    bare, plus, minus = [kernel(P * (edge + i * loop), even, odd) for i in (0, 1, -1)]
    # A second instrument uses a pure unit circulation at a compact neutral star.
    w = g.window((T - np.arange(T + 1)) * g.C / (2 * g.BASE))[:, None, None, None]
    pure = kernel(loop, w, 0)[:, 0]
    local = F ** (g.Q**2 / 16)
    unit, control, *_, a, b = matched.banks(local)
    r = np.linalg.norm(pos @ g.B)

    def bank(weights):
        t = np.tile(weights, copies)
        # Entries are the source derivatives of the three real swap visibilities.
        straight = F * (t @ bare)
        left = F * L * (t @ plus)
        right = F * L * (t @ minus)
        return np.stack([straight, left, right], axis=1)

    readings = bank(unit)
    direct, left, right = readings.T
    index = P**2 * (left + right).mean() / (4 * H * KAPPA)
    strength = copies * unit @ g.Q**2
    coeff = F * L * P**4 * strength * FRONT / (2 * H * KAPPA)
    loop_slope = L ** (1 / P**2) * (np.tile(unit, copies) @ pure)
    pure_pred = L ** (1 / P**2) * strength * LOOP / r**3
    return dict(
        copies=copies,
        position=pos.tolist(),
        wait=T,
        slopes=readings.tolist(),
        index=index,
        leading_ratio=index * r / coeff,
        pilots=illumination(readings, L),
        edge_fraction=(2 * L * direct - left - right).mean() / (left + right).mean(),
        cross_fraction=np.max(abs(left - right)) / (left + right).mean(),
        half_source=bank(control)[:, 1:].mean() / readings[:, 1:].mean(),
        matched_ratio=bank(b)[:, 1:].mean() / bank(a)[:, 1:].mean(),
        loop_slope=loop_slope,
        loop_ratio=loop_slope / pure_pred,
    )


def ray(coeff, impact=48):
    length = impact / 8
    return dict(
        impact=impact,
        half_length=length,
        delay=2 * coeff * np.arcsinh(length / impact) / g.C,
        inward=2 * coeff * length / (impact * np.hypot(length, impact)),
    )


def measure():
    E, _, coarse, G = g.grids(1024)
    delta = np.unique(
        [(0, 0)]
        + [tuple(p - a) for p in g.POSITIONS for source in g.layouts() for a in source],
        axis=0,
    )
    indices = {tuple(d): i for i, d in enumerate(delta)}

    def run(grid, times):
        F, _, (D, Y) = g.propagate(grid, delta, max(times), single=True)
        zero = D[0, indices[(0, 0)]]
        L = np.exp(-(P**2) * zero.sum() / 2)
        np.testing.assert_allclose(
            (zero - np.roll(zero, -1, axis=0)).sum(axis=1), 0, atol=3e-14
        )
        records = [
            read(E, F, L, (indices, D, Y), source, pos, t)
            for t in times
            for source in g.layouts()
            for pos in g.POSITIONS
        ]
        return F, L, records

    F, L, rows = run(G, g.TIMES)
    _, _, second = run(coarse, g.TIMES[:1])
    strength = F ** (g.Q**2 / 16) @ g.Q**2 / 2
    coeff = F * L * P**4 * strength * FRONT / (2 * H * KAPPA)
    return dict(
        writes=[tour(sign).tolist() for sign in (0, 1, -1)],
        edge=F,
        circulation=L,
        source=strength,
        coefficient=coeff,
        forecast=ray(coeff),
        records=rows,
        coarse_index=[r["index"] for r in second],
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replays require assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure()
    if args.verify:
        g.verify(result, json.loads((HERE / "response.json").read_text()))
        print(
            "Verified all 28 exterior predictions, controls and covariance comparison."
        )
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
