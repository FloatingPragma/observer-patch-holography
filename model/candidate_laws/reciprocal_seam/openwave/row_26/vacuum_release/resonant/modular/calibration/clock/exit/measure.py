"""Time the five optical ports on the independent hand and test the source clock."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from math import pi, log, sin
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.sparse.linalg import spsolve

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS
from model.candidate_laws.reciprocal_seam.openwave.row_27.charged_wave_ranging import (
    clock_reader as hand,
)
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.metric.measure import (
    CLOCKS,
)
from ...optical.measure import Detector, Survey, EDGES, PORTS, pilots, receipt, receiver
from ....measure import N, T, RING, WORDS, Modes, rim, swap_term
from ..measure import setup, rounded

HERE = Path(__file__).resolve().parent
SEED = 207459  # existing Level 4 optical detector seed


def calibration(det, stops):
    """Use a spare two-owner hand with both charges zero on the same chart."""
    blocked = set(RING)
    for i, port in enumerate(PORTS):
        station = receiver(det, i)
        blocked.update((station["hinge"], station["lower"], *station["colours"]))
        blocked.update(a for a, b in rim(det.s, port))
    depth = nx.multi_source_dijkstra_path_length(nx.Graph(det.s.full.seams), RING)
    edge = min(
        (e for e in det.idx if blocked.isdisjoint(e)),
        key=lambda e: (max(depth[x] for x in e), e),
    )
    assert swap_term(0, 4).flux == swap_term(4, 0).flux == 0
    rng = np.random.default_rng(SEED)
    bounds = {}
    total = 2 * hand.CHECKPOINTS * len(stops)
    for t in stops:
        panel = hand.hand_counts(0, t, 1.0, rng.uniform(-3, 3), hand.CHECKPOINTS, rng)
        lo, hi = hand.elapsed(panel, total)
        assert lo <= t <= hi
        bounds[str(t)] = dict(
            bins=panel["moved_and_quarter_turned"], duration=hand.outward((lo, hi))
        )
    return dict(
        edge=list(edge), shots=hand.SHOTS, seed=SEED, tail=hand.TAIL, panels=bounds
    )


def paths(det):
    g, d = pilots(det)
    columns = [det.idx[tuple(sorted(e))] for e in EDGES]
    centre = det.ch.C[:, det.faces[0]].toarray().ravel()
    orientation = centre[columns].astype(int)
    assert np.count_nonzero(centre) == 5 and min(abs(orientation)) == 1
    c = g @ orientation

    def first(a):
        assert np.all(np.any(a != 0, axis=0))
        return np.argmax(a != 0, axis=0)

    a, b, r = first(g), first(d), first(c)
    assert a.max() == 3 and b.max() == 4 and min(r) == max(r) == 2
    # Keep all ordered paths. Check the common hand setting on the distinct delays.
    clock = calibration(det, sorted(map(int, set(b.flat) | set(a.flat) | set(r))))

    def limits(t):
        return clock["panels"][str(t)]["duration"]

    ranges = []
    for edge in a.T:
        for p, q in combinations(edge, 2):
            ranges.append(
                [
                    p * q / 2,
                    limits(p)[0] * limits(q)[0] / limits(2)[1],
                    limits(p)[1] * limits(q)[1] / limits(2)[0],
                ]
            )
    gap = min(abs(z) for seq in (g, d, c) for z in seq[:5].flat if z)
    assert np.array_equal(b, b.T)
    printout = dict(
        angles=clock,
        source_sign=orientation.tolist(),
        contact_to_port=a.T.tolist(),
        port_to_port=b.T.tolist(),
        centre_to_port=r.tolist(),
        early_nonzero_floor=str(gap),
        first_four=[
            [[str(z) for z in row] for row in np.column_stack([g[i], c[i], d[i]])]
            for i in range(1, 5)
        ],
        distinct_pair_candidates=sorted(set(p[0] for p in ranges)),
        hand_interval=[min(p[1] for p in ranges), max(p[2] for p in ranges)],
    )
    return columns, printout


def parity_bounds(det, columns, shell):
    """Lower bounds on a sign change of the dressed swap during a c2 wait."""
    data = {}
    modes = Modes(det)
    for e, i in zip(EDGES, columns):
        indices = det.ch.C.getrow(i).indices
        metric = sum(Q(6, int(det.ch.area6[j])) for j in indices)
        assert metric == Q(11, 5)
        a, b = e
        writes = Counter(abs(swap_term(w.get(a, 0), w.get(b, 0)).flux) for w in WORDS)
        assert writes == {0: 2, 1: 4, 4: 4}
        weights = ((det.ch.C.getrow(i) @ modes.faces).ravel() / modes.factor) ** 2
        records = [m for m in shell["moves"] if tuple(m["edge"]) == tuple(sorted(e))]
        assert len(records) == 10
        q2 = np.array([m["write"] ** 2 for m in records])
        phases = np.array([m["difference"] for m in records]) / (108 * shell["scale"])
        assert max(m["error"] for m in records) / (108 * shell["scale"]) < 1e-10
        for n, factor in ((2, 3), (3, 4), (4, 3)):
            loss = factor * metric / (18 * 2 * 18 * 3)
            floor = sum(
                Q(count, 20) * (1 - 1 / (1 + q * q * loss))
                for q, count in writes.items()
            )
            gram = np.sum(weights * (np.exp(-1j * n * modes.theta) - 1))
            corr = np.exp(q2 * gram - 1j * n * phases)
            probability = (1 - corr.real.mean()) / 2
            assert -gram.real > float(loss) and probability > float(floor)
            entry = data.setdefault(
                str(n),
                dict(
                    loss=str(loss),
                    swap_flip_lower=str(floor),
                    bare_swap_flip=round(float(probability), 8),
                ),
            )
            assert abs(entry["bare_swap_flip"] - probability) < 1e-8
    return data, modes


def charged_hands(det, modes, rho):
    """Two charged samplers mounted on fresh copies with all ten sources."""
    i, j = CLOCKS[0][:2]
    assert all(c[:2] == (i, j) and not set(c).intersection(RING) for c in CLOCKS)
    graph = nx.Graph(det.s.full.seams)
    L = nx.laplacian_matrix(graph, nodelist=range(len(graph)))
    b = np.zeros(len(graph), dtype=np.int64)
    b[i], b[j] = -1, 1
    scale = 2**46
    raw = spsolve(L[1:, 1:], b[1:])
    assert abs(raw).max() < 2
    z = np.r_[0, np.rint(scale * raw).astype(np.int64)]
    residual = scale * b - L @ z
    assert abs(residual).max() < 100
    depth = max(nx.single_source_shortest_path_length(graph, 0).values())
    # Total absolute charge <=24 in left + right + twice the source.
    error = Q(int(abs(residual).sum()) * depth * 24, 36 * scale)
    assert error < Q(1, 10**7)
    q = np.array([[CHARGE_THIRDS[w.get(v, 0)] for v in RING] for w in WORDS])
    assert not np.any(q.sum(axis=0))
    source = 2 * q @ z[list(RING)]
    d = 3 * (det.ch.C.getrow(det.idx[i, j]) @ modes.faces).ravel() / modes.factor
    visibility = np.exp(-d @ d / 2)
    result = []
    for c in CLOCKS:
        blank = int(z[list(c)] @ np.array([-3, -3, 2, 2, 2]))
        rates = (blank + source) / (36 * scale)
        assert rates[0] == rates[1] or abs(rates[0] - rates[1]) < 2 * float(error)
        assert abs(rates[2] - rates[3]) > 0.0021 + 2 * float(error)
        assert abs(rho[1:, 2, 3]).min() > 1e-7
        assert abs(rates - rates.mean()).max() + 2 * float(error) < 0.0026
        record = visibility * np.exp(1j * np.outer(np.arange(4), rates)).mean(axis=1)
        angles = np.abs(np.angle(record))
        result.append(
            dict(
                owners=list(c),
                blank=blank / (36 * scale),
                rates=rates.tolist(),
                quadratures=np.column_stack((record.real, record.imag)).tolist(),
                angles=angles.tolist(),
                candidates=[
                    angles[2] * angles[3] / angles[2],
                    angles[3] ** 2 / angles[2],
                ],
            )
        )
    return dict(error=str(error), depth=depth, scale=scale, banks=result)


def survey():
    det = Detector(Survey(4))
    run, digest, _, _, rho = setup()
    signed = receipt(det.s)
    assert all(signed[k] == v for k, v in run.items())
    parent = HERE.parent / "readings.json"
    source = HERE.parents[3] / "readings.json"
    optical = HERE.parents[1] / "optical/readings.json"
    prior = json.loads(parent.read_bytes())
    modes = json.loads(source.read_bytes())
    timing = json.loads((HERE.parents[2] / "balance/readings.json").read_bytes())
    assert timing["steps"] == modes["signal"]["links"] == N
    assert (
        prior["run"] == timing["run"] == json.loads(optical.read_bytes())["run"] == run
    )
    np.testing.assert_allclose(
        np.diagonal(rho, axis1=1, axis2=2), 0.1, atol=1e-14, rtol=0
    )
    assert digest == sha256(source.read_bytes()).hexdigest()
    columns, ray = paths(det)
    parity, modes_chart = parity_bounds(det, columns, modes["shell"])
    hands = charged_hands(det, modes_chart, rho)
    assert list(CLOCKS[0][:2]) == ray["angles"]["edge"]
    # Use the earlier duration settings, including the longest collective trial.
    collective = modes["signal"]["release"]
    for row in collective:
        assert abs(row["hand"] - sin(row["t"] / 2) ** 2) < 1e-9
    times = sorted({float(T), *timing["times"], *(row["t"] for row in collective)})
    length = max(max(s) for s in ray["contact_to_port"])
    max_step = Q(str(max(times))) / N
    flip = (3 * length * max_step / 2) ** 2
    # d=(2/3)sin²(u/2) >= (2/3)(u/pi)² on the first branch.
    # Use pi² < 10 before rounding to a rational upper bound.
    cap = Q(14, 10**9)
    assert 15 * flip < cap**2
    assert ray["hand_interval"][0] > 2.9 and cap < log(1.5) / pi
    return dict(
        run=run,
        source_sha256=digest,
        clock_sha256=sha256(parent.read_bytes()).hexdigest(),
        optical_sha256=sha256(optical.read_bytes()).hexdigest(),
        ldc=det.digests,
        ring=list(RING),
        ports=list(PORTS),
        readers=[receiver(det, i)["reader"] for i in range(5)],
        rays=ray,
        free_field=parity,
        passive_hands=hands,
        source_hand=dict(
            full_intervals=times,
            comparisons=N,
            steps_tested=length,
            max_sign_flip=str(flip),
            max_first_branch_angle=str(cap),
        ),
        target=prior["conditional_diamond"]["central_exposure"],
        proper_first_exit=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    replay = rounded(survey())
    if parser.parse_args().verify:
        assert replay == json.loads((HERE / "readings.json").read_bytes())
        print("Verified all optical marks, clock intervals and source bounds.")
    else:
        print(json.dumps(replay, indent=2))
