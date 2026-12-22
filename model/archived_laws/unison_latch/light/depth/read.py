"""Read the two existing L0 archives. No simulator state or new runs."""

import json
from math import asin, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ....unison_reply import packet
from ... import acquire as ordinary
from .. import acquire, read as light
from ..replica import acquire as replica

OUTPUT = Path(__file__).with_suffix(".json")
LOOP = 10
EDGE = 23
RHO = light.RHO
Z = sqrt(1 - RHO**2)
DELTA = light.SPEED
SLOW = 0.95
DELAY = 0.1
OTHER = -0.4


def frame(info):
    n, mesh = light.placement(info)
    ((vertices, edges, reverse),) = mesh.rings
    np.testing.assert_array_equal(vertices, np.arange(12))
    if LOOP not in info["faces"][8] or 8 not in mesh.pair[EDGE]:
        raise ValueError("missing home 8 detector")
    p = n[edges].sum(axis=1)
    p /= np.linalg.norm(p, axis=1)[:, None]
    incidence = np.zeros((30, 12))
    incidence[edges, vertices[:, None]] = 1 - 2 * reverse.astype(int)
    steps = light.graph(mesh)
    np.fill_diagonal(steps, 0)
    return n, p, incidence, 1 + steps[:, edges].min(axis=2)


def distances(dot, z1, z2):
    """Angular distance of two S³ positions with fixed last coordinates."""
    product = z1 * z2 + sqrt(1 - z1**2) * sqrt(1 - z2**2) * dot
    return np.arccos(np.clip(product, -1, 1))


def models(dot, source_loop=False, receiver_loop=True):
    """Each model extends the off-site seam fit. Times are in origin periods."""
    surface = distances(dot, 0, 0)
    for name, z in (("same", Z), ("split", OTHER), ("reflected", -Z)):
        yield (
            name,
            distances(dot, z if source_loop else Z, z if receiver_loop else Z) / DELTA,
        )
    yield "surface", surface / DELTA
    yield "delayed", surface / DELTA + (DELAY if receiver_loop else 0)
    yield "slower", surface / (SLOW if receiver_loop else DELTA)


def response(archive):
    (key, _, (info, t, h)), *arms = archive.load()
    ref = next(
        r
        for arm, _, r in ordinary.load("fit")
        if arm == ("random", 0, 0, archive.SEED, None)
    )
    if key != (-1, 0) or info != ref[0]:
        raise ValueError("different reference")
    np.testing.assert_array_equal(h, ref[2])
    for k in t:
        np.testing.assert_array_equal(t[k], ref[1][k])
    n, p, incidence, graph = frame(info)
    raw, closes, sources, signs = [], [], [], []
    for (s, sign), _, (j, u, g) in arms:
        if info != j or len(g) < 3:
            raise ValueError("changed load record or short delivery")
        np.testing.assert_array_equal(h, g)
        for name in ("lab", "view"):
            np.testing.assert_array_equal(u[name], t[name])
        for name in ("lo", "hi"):
            expected = t[name][0].copy()
            expected[s] += sign * archive.SHIFT
            np.testing.assert_allclose(u[name][0], expected, atol=1e-14, rtol=0)
        raw.append(u["rate"] - t["rate"])
        closes.append(u["close"] - t["close"])
        sources.append(s)
        signs.append(sign)
    source = np.array(sources)
    rates = np.stack(raw)
    close = np.stack(closes)
    primary = light.LEVELS[0]
    first = np.stack([light.first(r, 0, primary).min(axis=1) for r in rates])
    dot = n[source] @ p.T
    off = source[:, None] != np.arange(30)
    seam = np.stack([light.first(c, 0, primary) for c in close])
    loop_errors = {}
    seam_errors = {}
    for name, times in models(dot):
        loop_errors[name] = int(np.count_nonzero(np.ceil(times) != first))
    for name, times in models(n[source] @ n.T, receiver_loop=False):
        seam_errors[name] = int(np.count_nonzero(np.ceil(times[off]) != seam[off]))
    loop_errors["relay"] = int(np.count_nonzero(graph[source] != first))
    loop_errors["wrong_address"] = int(
        np.count_nonzero(np.roll(graph[source], 1, axis=1) != first)
    )
    controls = []
    for tol in light.LEVELS:
        starts = np.stack([light.first(r, 0, tol) for r in rates])
        wrong = starts != graph[source, :, None]
        controls.append(
            dict(
                tolerance=tol,
                per_channel_errors=wrong.sum(axis=(0, 1)).tolist(),
                max_channel_errors=int(
                    np.count_nonzero(starts.min(axis=2) != graph[source])
                ),
            )
        )

    # Predict both time and signed change of the first remote close from rates.
    # The first argument of light.first is a T x detector table.
    central = (2 * rates[..., 1] - 3 * rates[..., 3]) / 5
    predicted = -(2 / 5) * (central @ incidence.T)
    when = np.stack([light.first(c, 0, primary) for c in predicted])
    row, target = np.nonzero(off)
    w = when[off] - 1
    if not (w < close.shape[1]).all():
        raise ValueError("missing rate prediction")
    value = predicted[row, w, target]
    measured = close[row, w, target]
    for a, (_, _, (_, u, _)) in enumerate(arms):
        prior = np.arange(len(h))[:, None] < when[a]
        prior[:, source[a]] = False
        for name in ("lo", "hi"):
            np.testing.assert_array_equal(u[name][prior], t[name][prior])
    local = []
    for i, s in enumerate(source):
        if s not in (2, 11):
            continue
        local.append(
            dict(
                source=int(s),
                sign=int(signs[i]),
                close_23=float(close[i, 0, EDGE]),
                rate_10_max=np.abs(rates[i, :2, LOOP]).max(axis=1).tolist(),
            )
        )
    return dict(
        opening=archive.SEED,
        receipts=packet.digest(archive.paths("response")[0]),
        matched_arms=len(arms),
        seam_count=int(off.sum()),
        seam_errors=seam_errors,
        loop_count=first.size,
        loop_errors=loop_errors,
        onset_histogram=np.bincount(first.ravel())[1:].tolist(),
        controls=controls,
        at_8=local,
        rate_to_close=dict(
            incidence_rank=int(np.linalg.matrix_rank(incidence)),
            timing_errors=int(np.count_nonzero(when[off] != seam[off])),
            max_abs_error=float(np.max(abs(value - measured))),
            min_abs_signal=float(np.min(abs(measured))),
            reversed_sign_errors=int(np.count_nonzero(abs(value + measured) > primary)),
        ),
    )


def report():
    info = next(acquire.load())[2][0]
    n, p, _, _ = frame(info)
    dot = n @ p[LOOP]
    # Witnesses for the common latitude exclusion with a free loop bearing.
    x = sqrt((1 - 1 / sqrt(5)) / 2)
    near = np.flatnonzero(dot > 0.8)
    second = np.flatnonzero(np.isclose(dot, x))
    rho_min = sin(pi / 5) / sin(2 * pi / 5)
    gap = 2 * (asin(rho_min / 2) - asin(rho_min * sqrt((1 - x) / 2)))
    probes = {}
    for label, direction, vertex in (
        ("seam_23", n[EDGE], False),
        ("loop_7", p[7], True),
    ):
        probes[label] = {
            key: float(t)
            for key, t in models(p[LOOP] @ direction, True, vertex)
            if key in ("split", "reflected", "delayed", "slower")
        }
    return dict(
        status="retrospective matched readings on Unison Latch, conditional point models",
        ordinary=packet.digest(ordinary.paths("fit")[0]),
        parameters=dict(seam_z=Z, split_z=OTHER, speed=DELTA, slower=SLOW, delay=DELAY),
        at_8=dict(
            face=info["faces"][8],
            close=EDGE,
            loop=LOOP,
            nearest_sources=near.tolist(),
            next_sources=second.tolist(),
            conditional_latitude_gap=gap,
        ),
        archives=[response(a) for a in (acquire, replica)],
        proposed_vertex_10_source_times=probes,
    )


if __name__ == "__main__":
    OUTPUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
