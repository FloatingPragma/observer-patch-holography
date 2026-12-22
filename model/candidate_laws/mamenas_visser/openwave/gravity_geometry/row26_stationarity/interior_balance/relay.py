"""All native setting histories along an addressed indoor-to-outdoor mark route."""

from collections import deque
import math
from pathlib import Path
import sys

import numpy as np
from count_bounds import interval

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "boundary_transmission"))
from transmission import (  # noqa: E402
    AXES,
    B,
    NATIVE_EDGES,
    S,
    collect_topology,
    law,
    material,
    readout_basis,
)  # noqa: E402
from weighted import chart  # noqa: E402

IDENTITY = np.eye(6)
GATES = {e: law.seam_kraus(e, math.sqrt(2)) for e in NATIVE_EDGES}
ALL_LINES = [readout_basis(axis) for axis in AXES]
ALPHA = 0.01 / 65536
TAG = 1 / 128


def inside_gate(a, b):
    return GATES[tuple(sorted((a, b)))]


def active_probability(rho, meter):
    aa, bb, ab = [
        (1 - law.probability(a, b)) / 2
        for a, b in ((rho, rho), (meter, meter), (rho, meter))
    ]
    return ab * (1 - aa * bb)


def nearest_routes(source, gateways):
    front = deque([(source,)])
    selected = []
    while front:
        path = front.popleft()
        if selected and len(path) > len(selected[0]):
            break
        if path[-1] in gateways:
            selected.append(path)
        else:
            for a, b in NATIVE_EDGES:
                if path[-1] in (a, b):
                    target = b if a == path[-1] else a
                    if target not in path:
                        front.append(path + (target,))
    return sorted(selected)


def route_gain(path, line):
    gain = 0.5
    for a, b in zip(path, path[1:]):
        moved = law.channel(inside_gate(a, b), line)
        gain *= (1 - law.probability(moved, line)) / 2
    return gain


def histories(path, stock, line, *, pinched=False, launch=None):
    # The first sender can be mixed. Every receiving probe is a known sharp line.
    if launch is None:
        launch = line
    states = [((), 1.0, stock)]
    for a, b in zip(path, path[1:]):
        next_rows = []
        for word, weight, sender in states:
            act = active_probability(sender, line)
            for hit, chance in ((0, 1 - act), (1, act)):
                gate = inside_gate(a, b) if hit and not pinched else law.SECTORS
                next_rows.append(
                    (word + (hit,), weight * chance, law.channel(gate, line))
                )
        states = next_rows
    all_probs = []
    for word, weight, sender in states:
        p = active_probability(sender, launch)
        all_probs.extend([weight * (1 - p), weight * p])
    return np.clip(np.array(all_probs), 0, 1)


def calibration(rng, n):
    # Use independent ordinary calibration and selection streams.
    c, external, sha, _ = collect_topology()
    gateways = {e["port"]: e for e in external}
    pick_rng = np.random.default_rng(140599)
    selected = []
    slopes = []
    high = []
    low = []
    table = []
    candidates = []

    for i, lines in enumerate(ALL_LINES):
        ranking = []
        for path in nearest_routes(i, gateways):
            theory = [route_gain(path, line) for line in lines]
            k = pick_rng.binomial(2**34, theory)
            ranking.append((min(k), path, k.tolist()))
        _, path, _ = max(ranking, key=lambda one: (one[0], tuple(-q for q in one[1])))
        selected.append(path)
        candidates.append(
            [
                dict(
                    path=list(x[1]), orthogonal_source_pulses=x[2], count_per_line=2**34
                )
                for x in ranking
            ]
        )
        assay = []
        est = []
        lower = []
        upper = []
        for j, line in enumerate(lines):
            perp = (IDENTITY - line) / 5
            shots = histories(path, perp, line)
            null = histories(path, line, line)
            assert abs(sum(shots) - 1) < 1e-12 and abs(sum(null) - 1) < 1e-12
            g = float(sum(shots[1::2]))
            assert abs(g - route_gain(path, line)) < 1e-14
            assert max(null[1::2]) < 1e-14
            raw = rng.multinomial(n, shots / shots.sum())
            k = int(sum(raw[1::2]))
            lo, hi = interval(k, n, ALPHA)
            assert lo < g < hi
            pin = histories(path, perp, line, pinched=True)
            assert len(path) == 1 or sum(pin[1::2]) < 1e-14
            wrong = histories(path, line, line, launch=ALL_LINES[i][(j + 1) % 6])
            # With the launch and final reference deliberately orthogonal, the
            # idle arm already activates, destroying the no-background property.
            assert abs(sum(wrong[1::2]) - 0.5) < 1e-14
            assay.append(
                dict(
                    line=j,
                    orthogonal_native_histories=raw.tolist(),
                    matched_endpoint_probability=float(sum(null[1::2])),
                    gain=g,
                    estimate=k / n,
                    bounds=[lo, hi],
                    pinched_terminal=float(sum(pin[1::2])),
                    wrong_final_reference=float(sum(wrong[1::2])),
                )
            )
            est.append(k / n)
            lower.append(lo)
            upper.append(hi)
        table.append(assay)
        slopes.append(est)
        low.append(lower)
        high.append(upper)
    return (
        selected,
        np.array(slopes),
        np.array(low),
        np.array(high),
        dict(
            cell=c,
            source_sha=sha,
            exterior=external,
            route_selection=candidates,
            chosen=selected,
            ordinary_lines=table,
            calibration_shots=n,
        ),
    )


def stock_at(address, variations):
    if address not in variations:
        return material(address, S, B)
    family, t = variations[address]
    return chart(address, address, family, t)


def spectra(variations):
    return np.array(
        [
            [law.probability(stock_at(i, variations), line) for line in lines]
            for i, lines in enumerate(ALL_LINES)
        ]
    )


def tag_certificate(paths, variations):
    min_eigen = 1.0
    error = 0.0
    for owner, path in enumerate(paths):
        for line in ALL_LINES[owner]:
            for port in path[1:]:
                sigma = stock_at(port, variations)
                residual = (sigma - TAG * line) / (1 - TAG)
                min_eigen = min(min_eigen, np.linalg.eigvalsh(residual).min())
                error = max(
                    error,
                    float(np.max(np.abs(TAG * line + (1 - TAG) * residual - sigma))),
                )
                assert abs(np.trace(residual) - 1) < 2e-14
    assert min_eigen > 0 and error < 1e-14
    return dict(
        inside_tag_each=TAG,
        mixed_remainder_min_eigenvalue=min_eigen,
        single_copy_mean_error=error,
        independent_inside_tags_by_source=[4 * (len(path) - 1) for path in paths],
        event_fraction_by_source=[TAG ** (4 * (len(path) - 1)) for path in paths],
    )
