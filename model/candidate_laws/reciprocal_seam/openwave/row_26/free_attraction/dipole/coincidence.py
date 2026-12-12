"""Coherent echo clocks receiving two marked waves beside the matched four-hub source."""

import argparse
from itertools import product
import json
from math import asin, log, sqrt
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix

from .....electric import SHARP_STOCKS, repair_terms
from ....experiments.star_source.chart import enroll_graph, potentials, manifest
from ....experiments.star_source.compare import choose, SIGNS
from ....receipts import matches
from ....row_29.forced_step.forced_step import sphere_chart

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / "experiments/star_source"
DETECTORS = ((166, 1561), (167, 165))
H, KAPPA = 1 / 3, 18
SHOTS, SEED = 2**43, 2026121202
EPS = 2 * sqrt(log(2 * 128 / 0.01) / (2 * SHOTS))
DISK = 2 * sqrt(2) * EPS


def geometry():
    graph, reverse, mask, hubs, stock, _ = choose()
    chart = sphere_chart("Level 4", "archived", graph, reverse, mask)
    adj = enroll_graph(graph, mask)
    ends = np.array(chart.seams)
    net = nx.Graph(chart.seams)
    span = nx.shortest_path_length(net, hubs[0], hubs[2])
    assert span >= 2 * 21
    taken = stock | {a for contact in DETECTORS for a in contact}
    reference = []
    for a in chart.owners:
        if mask[a].all() and not taken.intersection({a, *graph[a]}):
            reference.append(a)
            taken.update({a, *graph[a]})
            if len(reference) == 2:
                break
    assert len(reference) == 2
    d = np.zeros((len(ends), 2))
    # All other openings are singles. No off-target strict candidate.
    loads = np.ones(len(graph), int)
    for i, (a, b) in enumerate(DETECTORS):
        loads[a], loads[b] = 2, 0
        terms = repair_terms(SHARP_STOCKS[2], SHARP_STOCKS[0])
        assert {t.flux for t in terms} == {0, 3}
        assert 2 * sum(t.amplitude**2 for t in terms if t.flux == 3) == 1
        d[chart.index[min(a, b), max(a, b)], i] = 3 if a < b else -3
    assert {frozenset((a, b)) for a, b in ends if abs(loads[a] - loads[b]) == 2} == set(
        map(frozenset, DETECTORS)
    )

    def read(demand):
        phi = potentials(adj, hubs, demand)
        return phi[ends[:, 0]] - phi[ends[:, 1]]

    fixed = read(
        [(a, -3) for a, b in DETECTORS]
        + [(int(y), 1) for x in reference for y in graph[x]]
    )
    source = []
    for signs in SIGNS:
        source.append(
            read(
                [
                    pair
                    for a, s in zip(hubs, signs, strict=True)
                    for pair in (
                        [(a, -3)] if s < 0 else [(int(y), 1) for y in graph[a]]
                    )
                ]
            )
        )
    source = np.array(source).T
    entries = [(i, f, t) for f, row in enumerate(chart.curl) for i, t in row.items()]
    i, f, t = zip(*entries, strict=True)
    C = coo_matrix((t, (i, f)), shape=(len(ends), chart.faces)).tocsr()
    assert np.max(abs(C.T @ source)) < 1e-10 and np.max(abs(C.T @ fixed)) < 1e-10
    face = min(
        f
        for f, row in enumerate(chart.curl)
        if any(hubs[0] in chart.seams[i] for i in row)
    )
    launch = C[:, face].toarray().ravel()
    assert np.max(abs(d.T @ launch)) == 0
    # Complementary sign banks cancel the mean cross work with the detector's
    # common field. This also applies to the common transverse pulse.
    external = json.loads((SOURCE / "readings.json").read_bytes())["registered"]
    assert (
        np.max(abs(np.sum(source * source, axis=0) / 18 - external["electric_energy"]))
        < 1e-10
    )
    p = external["matched"]["mixture_weight"]
    price = external["matched"]["source_ledger"]
    assert abs(p * price[0] + (1 - p) * price[1] - price[2]) < 1e-10
    electric = np.asarray(external["electric_energy"])
    assert np.max(abs(electric - electric[::-1])) < 1e-10
    a, b, c = electric[:3]
    pe = (c - b) / (a - b)
    assert 0 < pe < p < 1
    banks = np.array([[p, 1 - p, 0.0], [0.0, 0.0, 1.0], [pe, 1 - pe, 0.0]])
    # Equal electric-only mean persists after putting in both receivers,
    # on every strict branch. Pulse translations are orthogonal to source.
    for bits in product((0, 1), repeat=2):
        field = fixed + d @ bits
        costs = np.sum((source + field[:, None]) ** 2, axis=0) / 18
        values = banks @ ((costs + costs[::-1])[:3] / 2)
        assert abs(values[2] - values[1]) < 1e-10
        assert abs((values[0] - values[1]) - (p - pe) * (a - b)) < 1e-10
    return (
        C,
        np.array(chart.areas, float),
        d,
        fixed,
        source,
        launch,
        banks,
        {
            "detectors": DETECTORS,
            "compensating_hubs": reference,
            "face": face,
            "horizon_witness": span,
            "matched_weight": round(p, 10),
            "matched_ledger": round(price[2], 10),
            "electric_only_weight": round(float(pe), 10),
            "electric_only_price": round(float(c), 10),
            "banks": ["ledger matched", "crossed reference", "electric matched"],
        },
    )


def propagation(C, A, d, fixed, source, launch):
    # c5 Gaussian visibility and the three independently stepped waveforms.
    K = C.multiply(1 / np.sqrt(A))
    eigen, basis = eigh((K.T @ K).toarray(), driver="evd")
    assert abs(eigen[0]) < 1e-10 and eigen[1] > 1e-9 and eigen[-1] <= 9 + 1e-10
    w, U = eigen[1:], basis[:, 1:]
    v = U.T @ (K.T @ d)
    omega = np.sqrt(w * (1 - w / 36))
    angles = 2 * np.arcsin(np.sqrt(w) / 6)
    weights = v / np.sqrt(2 * KAPPA * w * omega)[:, None]
    flux = np.column_stack([d, launch])
    momentum = np.zeros((len(A), 3))
    integrated = np.zeros((2, 3))
    # Determine the same elapsed marked phase also by one end-point
    # comparison of the magnetic momenta, without summing the optical trace.
    dual = ((U / w) @ v) / np.sqrt(A)[:, None]
    step = H / KAPPA * d.T @ source
    assert np.max(abs(step + step[:, ::-1])) < 1e-10
    marks, phases, losses = [np.zeros(2)], {}, {}
    for n in range(1, 22):
        integrated += H / KAPPA * d.T @ flux
        momentum -= H * (C.T @ flux)
        flux += H * (C @ (momentum / A[:, None]))
        assert np.max(abs(integrated[:, 2] + dual.T @ momentum[:, 2] / KAPPA)) < 1e-10
        marks.append(integrated[:, 2].copy())
        g = weights.T @ ((1 - np.cos(n * angles))[:, None] * weights)
        plus, minus = np.array([1.0, 1.0]), np.array([1.0, -1.0])
        losses[n] = np.array([plus @ g @ plus, minus @ g @ minus])
        bare = 0.5 * np.diag(integrated[:, :2]) + n * H / KAPPA * d.T @ fixed
        phases[n] = np.array([bare.sum() + integrated[0, 1], bare[0] - bare[1]])
    return np.array(marks), phases, losses, step


def measure(rng, z):
    # Reconstruct <(X+iQ)(X±iQ)> from four independent joint sign settings.
    a, b = z
    signs = np.array([(a + b).real, (b - a).real, (a + b).imag, (a - b).imag]) / 2
    assert np.max(abs(signs)) <= 1 + 1e-12
    xx, qq, qx, xq = 2 * rng.binomial(SHOTS, (1 + signs) / 2) / SHOTS - 1
    obs = np.array([xx - qq + 1j * (qx + xq), xx + qq + 1j * (qx - xq)])
    assert np.max(abs(obs - z)) < DISK
    return obs


def interval(a, b):
    angle = np.angle(b * np.conj(a))
    error = asin(DISK / abs(a)) + asin(DISK / abs(b))
    assert abs(angle) + error < np.pi
    return angle - error, angle + error


def ratio(a, b):
    assert b[0] * b[1] > 0
    estimates = [x / y for x, y in product(a, b)]
    return [np.floor(1e7 * min(estimates)) / 1e7, np.ceil(1e7 * max(estimates)) / 1e7]


def run():
    meta = manifest()
    C, A, d, fixed, source, launch, banks, setup = geometry()
    marks, base, loss, step = propagation(C, A, d, fixed, source, launch)
    table = np.array([[1, 1], [1, -1]])
    rates = table @ step
    # The first two comparisons include a wave at the same relative age.
    # The last compares the same receiver at a deliberately delayed mark.
    contexts = ((12, (0,)), (20, (8,)), (20, ()), (20, (0,)), (20, (0, 8)), (21, (9,)))
    rng = np.random.default_rng(SEED)
    independent = np.random.default_rng(SEED + 1)
    amplitudes, readings = {}, {}
    for n, commands in contexts:
        marked = sum((table @ marks[n - t] for t in commands), np.zeros(2))
        signal = np.exp(1j * (base[n] + marked) - loss[n])
        z = signal[:, None] * np.exp(1j * n * rates)
        observed = ((z[:, :3] + z[:, ::-1][:, :3]) / 2) @ banks.T
        assert (
            np.max(
                abs(observed - signal[:, None] * (np.cos(n * rates[:, :3]) @ banks.T))
            )
            < 1e-11
        )
        assert np.min(np.cos(n * rates)) > 0
        amplitudes[n, commands] = observed
        readings[n, commands] = np.column_stack(
            [
                measure(independent if k == 2 else rng, val)
                for k, val in enumerate(observed.T)
            ]
        )
    both = amplitudes[20, (0, 8)]
    idle = amplitudes[20, ()]
    prompt = amplitudes[20, (0,)]
    delayed = amplitudes[20, (8,)]
    assert np.max(abs(both * idle - prompt * delayed)) < 1e-11
    expected = table @ marks[12]
    controls = []
    for i in range(2):

        def at(key, k):
            return readings[key][i, k]

        hands = [
            interval(at((12, (0,)), k), at((20, (8,)), k)) for k in range(len(banks))
        ]
        hand_ratio = ratio(hands[0], hands[1])
        electric_hand = ratio(hands[2], hands[1])
        delayed_ratio = ratio(interval(at((12, (0,)), 0), at((21, (9,)), 0)), hands[1])
        optical = [
            interval(at((20, ()), k), at((20, (8,)), k)) for k in range(len(banks))
        ]
        light_ratio = ratio(optical[0], optical[1])
        electric_light = ratio(optical[2], optical[1])
        assert hand_ratio[0] < 1 < hand_ratio[1]
        assert light_ratio[0] < 1 < light_ratio[1]
        assert electric_hand[0] < 1 < electric_hand[1]
        assert electric_light[0] < 1 < electric_light[1]
        assert not delayed_ratio[0] <= 1 <= delayed_ratio[1]
        assert all(x[0] < expected[i] < x[1] for x in optical)
        contrasts = abs(readings[20, ()][i])
        assert abs(contrasts[0] - contrasts[1]) > 2 * DISK
        assert abs(contrasts[2] - contrasts[1]) > 2 * DISK
        # Cross-check coincidence identity directly in simulated counts.
        both_obs, idle_obs, early_obs, late_obs = (
            readings[20, key][i] for key in [(0, 8), (), (0,), (8,)]
        )
        residual = abs(both_obs * idle_obs - early_obs * late_obs)
        assert max(residual) < 4 * DISK + 2 * DISK**2
        controls.append(
            dict(
                parity=["sum", "difference"][i],
                idle_visibility_at_20=np.round(abs(idle[i]), 10).tolist(),
                observed_visibility_at_20=np.round(contrasts, 10).tolist(),
                marked_phase=round(float(expected[i]), 10),
                marked_rate=round(
                    float(
                        np.angle(delayed[i, 0] * np.conj(amplitudes[12, (0,)][i, 0]))
                        / 8
                    ),
                    10,
                ),
                phase_increment_ratio=hand_ratio,
                wave_gain_ratio=light_ratio,
                electric_phase_increment_ratio=electric_hand,
                electric_wave_gain_ratio=electric_light,
                coincidence_residual=np.round(residual, 10).tolist(),
                one_more_tick=delayed_ratio,
            )
        )
    assert 4 * len(banks) * len(contexts) <= 128
    return dict(
        meta=meta,
        setup=setup,
        shots=SHOTS,
        seed=SEED,
        electric_seed=SEED + 1,
        visibility_error=round(DISK, 10),
        first_phase_ticks=[int(np.flatnonzero(abs(row) > 1e-10)[0]) for row in marks.T],
        joint_electric_rates=np.round(rates[:, :3], 10).tolist(),
        comparisons=controls,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    data = run()
    if args.verify:
        assert matches(HERE / "coincidence.json", data)
        print(
            "Verified the coherent clock, two stamped waves and equal-ledger control."
        )
    else:
        print(json.dumps(data, indent=2))
