"""A neutral source exchange, free field records and a disjoint parity reading."""

import argparse
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.modular.measure import (
    Detector,
    KAPPA,
    Modes,
    Survey,
    receipt,
    require,
)

HERE = Path(__file__).resolve().parent
A, B = (54, 60), (218, 241)
N = 24
HELD = 15
SCALE = 10**13
SIGNS = (-1, 1)
PAIRS = ((1, 1), (1, 4), (4, 1), (4, 4), (0, 4))


def switches(s, edge, q):
    """The − to + switch writes q on the sorted seam. All words are neutral."""
    u, v = edge
    c, d = sorted(set(map(int, s.g[v])) - {u})
    if q == 1:
        i, j = sorted(set(map(int, s.g[c])) - {v})
        minus = {u: 0, v: 1, c: 5, i: 2, j: 3}
    elif q == 4:
        minus = {u: 5, v: 1, c: 2, d: 3}
    else:
        require(q == 0, "Charge")
        minus = {u: 1, v: 2, c: 5, d: 3}
    plus = dict(minus)
    plus[u], plus[v] = minus[v], minus[u]
    for z, w, k in ((minus, plus, q), (plus, minus, -q)):
        require(sum(CHARGE_THIRDS[t] for t in z.values()) == 0, "Unbalanced")
        require(sorted(t for t in z.values() if t) == [1, 2, 3, 5], "Stocks")
        step = swap_term(z[u], z[v])
        require(
            (step.left, step.right, step.flux) == (w[u], w[v], k), "Wrong orientation"
        )
    return {-1: minus, 1: plus}


def exact_pilot(det):
    """Electric impulse on A. E_t has denominator 45**t, E_(-1)=E_0."""
    c = det.ch.C.tocoo()
    weights = [round(5 / x) for x in det.ch.area("corners")]
    assert set(weights) == {5, 6}
    edges = [(int(i), int(j), int(k)) for i, j, k in zip(c.row, c.col, c.data)]
    cur = [0] * det.ch.S
    cur[det.idx[A]] = 1
    prev = cur.copy()
    records = []
    for n in range(N + 1):
        records.append(Fraction(cur[det.idx[B]], 45**n))
        # At n=0, 2 E_0 − E_(-1) = E_0.
        nxt = [90 * u - (45**2 if n else 45) * v for u, v in zip(cur, prev)]
        curl = [0] * det.ch.F
        for i, j, k in edges:
            curl[j] += k * cur[i]
        for i, j, k in edges:
            nxt[i] -= k * weights[j] * curl[j]
        cur, prev = nxt, cur
    return records


def calibrate(det, m):
    unit = np.zeros((2, det.ch.S))
    unit[[0, 1], [det.idx[A], det.idx[B]]] = 1
    inc = m.D @ unit.T
    longitudinal = inc[:, 0] @ m.solve.solve(inc[:, 1])
    d = ((det.ch.C.T @ unit.T).T @ m.faces) / m.factor
    a, b = d
    n = np.arange(N + 1)
    phase = np.outer(n, m.theta)
    cosine = np.cos(phase) @ (a * b)
    sine = np.sin(phase) @ (a * b)
    pilot = exact_pilot(det)
    require(next(i for i, r in enumerate(pilot) if r) == 7, "Pilot front")
    E = unit[0, :, None].copy()
    flux = np.zeros((det.ch.F, 1))
    for r in pilot:
        np.testing.assert_allclose(E[det.idx[B], 0], float(r), atol=1e-14, rtol=0)
        det.step.step(E, flux)
    cumulative = np.array([float(sum(pilot[:i])) / (6 * KAPPA) for i in n])
    np.testing.assert_allclose(
        sine + n * longitudinal / (6 * KAPPA), cumulative, atol=1e-14, rtol=0
    )
    return unit, d, longitudinal, cosine, sine, cumulative, pilot


def opening(s, m, unit, q, p):
    left, right = switches(s, A, q), switches(s, B, p)
    require(set(left[-1]).isdisjoint(right[-1]), "Shared stock")
    states = {(i, j): left[i] | right[j] for i, j in product(SIGNS, repeat=2)}
    minima = {}
    for w, stocks in states.items():
        charges = np.zeros(m.owners)
        for k, t in stocks.items():
            charges[k] = CHARGE_THIRDS[t]
        require(charges.sum() == 0, "Charge")
        minima[w] = m.D.T @ m.solve.solve(charges[1:])
    # Check each booked swap and its Gauss field in every input sector.
    currents = {}
    for w, stocks in states.items():
        i, j = w
        for r, ((u, v), z) in enumerate(((A, (-i, j)), (B, (i, -j)))):
            change = swap_term(stocks[u], stocks[v])
            out = dict(stocks)
            out[u], out[v] = change.left, change.right
            require(out == states[z], "Final stocks")
            currents[w, r] = change.flux
            np.testing.assert_allclose(
                m.D @ (minima[w] + change.flux * unit[r] - minima[z]), 0, atol=1e-12
            )
    energy = {w: x @ x / (6 * KAPPA) for w, x in minima.items()}
    return energy, currents


def local(d, currents):
    """Read both opening swaps on separate copies, retaining all outcomes."""
    records = []
    for i in (0, 1):
        writes = [currents[w, i] for w in product(SIGNS, repeat=2)]
        amplitudes = np.array(writes)[:, None] * d[i]
        common = np.exp(-np.sum(amplitudes**2, axis=1) / 2).mean()
        records.append((1 - np.array(SIGNS) * common) / 2)
    return np.rint(np.array(records) * SCALE).astype(np.int64)


def arms(n, d, theta, energy, currents):
    """Direct sum of the eight opening paths, without the transfer formula."""
    paths = list(product(SIGNS, SIGNS, (0, 1)))
    words = [((-i if turn else i), j) for i, j, turn in paths]
    z = np.array([currents[(i, j), 0] * turn * d[0] for i, j, turn in paths]) * np.exp(
        -1j * n * theta
    )
    # The probe compares a parked path with an exchanged one. Distinct
    # material outputs are orthogonal. No final field outcome is selected.
    shift = np.array([currents[w, 1] * d[1] for w in words])
    phase = np.exp(1j * (z.conj() * shift).sum(1).imag)
    target = [(i, -j) for i, j in words]
    weight = np.array([[w == t for t in target] for w in words])
    overlap = z.conj() @ (z + shift).T
    overlap -= (
        np.sum(abs(z) ** 2, axis=1)[:, None] / 2
        + np.sum(abs(z + shift) ** 2, axis=1) / 2
    )
    kernel = weight * np.exp(overlap) * phase
    np.testing.assert_allclose(kernel, kernel.conj().T, atol=1e-14)
    amps = np.array(
        [
            [
                (a if i == 1 else 1) * (b if j == 1 else 1) * (1j * gate if turn else 1)
                for i, j, turn in paths
            ]
            for a, b, gate in product(SIGNS, repeat=3)
        ]
    )
    amps = amps * np.exp(-1j * n * np.array([energy[w] for w in words])) / np.sqrt(8)
    parity = np.einsum("ri,ij,rj->r", amps.conj(), kernel, amps)
    require(
        abs(parity.imag).max() < 1e-13 and abs(parity.real).max() < 1 + 1e-13,
        "Probe parity",
    )
    return (1 - parity.real.reshape(2, 2, 2)) / 2


def experiment():
    s = Survey(4)
    det = Detector(s)
    run = receipt(s)
    require(KAPPA == 18, "Unit")
    for depth, edge in ((6, A), (12, B)):
        require(tuple(sorted(s.packet(depth)[1:3])) == edge, "Survey contact")
        require(
            all(s.dual.degree(i) == 6 for i, _ in s.full.sides[s.bond(depth)]),
            "Curved vertex",
        )
    m = Modes(det)
    unit, d, L, D, W, R, pilot = calibrate(det, m)
    rows = {}
    for q, p in PAIRS:
        energy, currents = opening(s, m, unit, q, p)
        v = sum(j * x for (i, j), x in energy.items()) / 4
        cross = sum(i * j * x for (i, j), x in energy.items()) / 4
        np.testing.assert_allclose(cross, q * p * L / (12 * KAPPA), atol=1e-15, rtol=0)
        F = np.exp(-(np.array([q, p]) ** 2) * np.sum(d * d, axis=1) / 2)
        local_bins = local(d, currents)
        np.testing.assert_allclose(
            (local_bins[:, 0] - local_bins[:, 1]) / SCALE, F, atol=1.01 / SCALE, rtol=0
        )
        observed = np.array(
            [arms(n, d, m.theta, energy, currents) for n in range(N + 1)]
        )
        np.testing.assert_allclose(
            observed[0],
            np.broadcast_to(
                ((1 - np.array(SIGNS) * F[1]) / 2)[None, :, None], (2, 2, 2)
            ),
            atol=1e-14,
        )
        result = (observed[:, :, :, 1] - observed[:, :, :, 0]) / 2
        scalar = (
            -F.prod()
            * np.cos(2 * v * np.arange(N + 1))
            * np.sinh(q * p * D)
            * np.sin(q * p * R)
            / 2
        )
        forecast = scalar[:, None, None] * np.outer(SIGNS, SIGNS)
        np.testing.assert_allclose(result, forecast, atol=1e-14, rtol=0)
        bins = np.rint(observed * SCALE).astype(np.int64)
        require((bins[:8, :, :, 0] == bins[:8, :, :, 1]).all(), "Early response")
        if q:
            require(
                abs(scalar[HELD]) > 1e-9 and scalar[13] * scalar[14] < 0, "Pulse sign"
            )
        else:
            require((bins[:, :, :, 0] == bins[:, :, :, 1]).all(), "Colour control")
        rows[f"{q}_{p}"] = dict(
            potentials=[[round(float(energy[i, j]), 15) for j in SIGNS] for i in SIGNS],
            gaps=F.round(14).tolist(),
            local_bins=local_bins.tolist(),
            probe_bins=bins.tolist(),
            held_positive=float(f"{scalar[HELD]:.11g}"),
        )
    return dict(
        run={k: v for k, v in run.items() if k != "packet_overlap"},
        ldc=det.digests,
        settings=[
            dict(
                edge=list(edge),
                minus={
                    str(q): {str(a): b for a, b in switches(s, edge, q)[-1].items()}
                    for q in ([0, 1, 4] if edge == A else [1, 4])
                },
            )
            for edge in (A, B)
        ],
        signs=list(SIGNS),
        scale=SCALE,
        held=HELD,
        unit=KAPPA,
        longitudinal=round(float(L), 15),
        D=D.round(15).tolist(),
        W=W.round(15).tolist(),
        pilot=[str(y) for y in pilot],
        rows=rows,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    data = experiment()
    if args.verify:
        old = json.loads((HERE / "readings.json").read_text())
        for k in ("run", "ldc", "settings", "signs", "scale", "held", "unit", "pilot"):
            require(data[k] == old[k], "Apparatus")
        for k in ("D", "W", "longitudinal"):
            np.testing.assert_allclose(data[k], old[k], atol=1e-13, rtol=0)
        require(data["rows"].keys() == old["rows"].keys(), "Preparations")
        for name, row in data["rows"].items():
            for k in (
                "potentials",
                "gaps",
                "held_positive",
                "probe_bins",
                "local_bins",
            ):
                np.testing.assert_allclose(
                    row[k],
                    old["rows"][name][k],
                    atol=1 if k.endswith("_bins") else 1e-13,
                    rtol=0,
                )
        print(
            "Verified neutral pairs, coherent paths, causal cancellation and held response."
        )
    else:
        print(json.dumps(data, indent=2))
