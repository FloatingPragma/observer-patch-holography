"""Compare a compact charged launch with distant reports of the same two stocks."""

from math import pi

import numpy as np

from .....reciprocal_seam.electric import repair_terms
from ....research.free_records.box import cli
from . import guide, meter, modes
from .guide import CELLS, DISTANT, N, X, Guide

OFFSETS = (0, -1, 1, -4, 4, -8, 8, -20, 20)
MESH = 4096


def ports(a, b):
    """Sign readout on the alternatives in (A + z B)/sqrt(2). Retain misses."""
    return [[float(abs(a+s*z*b)**2/4) for s in (1, -1)] for z in (1, 1j)]


def strict(f):
    """Use both original collars, with the double on the right of X."""
    before = guide.fields(f)[X]+3
    states = np.zeros((2, N, N), complex)
    for term in repair_terms(0, 6, before):
        x = X if term.left == 5 else X+1
        assert {term.left, term.right} == {4, 5}
        assert term.flux == before - 3*(x == X)
        states[term.collar[0], x, 2*X+1-x] += float(term.amplitude)
    assert np.array_equal(states[0], states[1])
    assert abs(np.linalg.norm(states[0])**2-0.5) < 1e-14
    return np.sqrt(2)*states[0]


def close(v):
    x, y = np.indices(v.shape)
    return float(np.sum(abs(v[abs(x-y) <= 7])**2))


def unfiltered(device, f):
    """No prefix or postselection. Read the actual sharp opening at each stop."""
    raw = strict(f)
    marked = np.zeros_like(raw)
    marked[X, X+1] = 1
    other = marked.T.copy()
    results = []
    for n in range(21):
        if n in (0, 1, 4, 8, 12, 16, 20):
            results.append(dict(count=5*n, close=close(raw),
                                marked=(close(marked)+close(other))/2))
        if n < 20:
            for v in (raw, marked, other):
                device.advance(v)
    return results


def clocks(q, standard):
    clock = []
    for a, b in zip(q, standard, strict=True):
        assert max(abs(a[X, DISTANT]), abs(b[X, X+1])) < 1e-12
        clock.append(ports(a[X, X+1], b[X, DISTANT]))
    return clock


def branch(device, v, standard, zero, separated):
    """The flight uses the archived matchings. The clock compares two upper addresses."""
    q = [v, device.release(v), device.release(v, 2)]
    clock = clocks(q, standard)
    edge = clocks(q, separated)
    z0 = meter.fringe(clock[0])[0]
    z1 = meter.fringe(clock[1])[0]
    angle = float(-np.angle(z1/z0))
    central = slice(X, X+2)
    err = q[1][central]-np.exp(-1j*(angle+zero))*v[central]
    right = [round(float(np.sum(abs(a[X+2:])**2)), 10) for a in q[:2]]
    scores = []
    for a in q:
        row = np.arange(X, X+2)[:, None]
        dist = abs(row-np.arange(N))
        scores.append(float(CELLS*np.sum(abs(a[central][dist <= 7])**2)))
    return dict(
        clock=clock, right=right, relative_phase=angle, current=CELLS*(right[1]-right[0]),
        central_seven=scores, edge_clock=edge, separation_cost=meter.binding(edge, MESH),
        adjacent=float(CELLS*sum(abs(v[x, x+j])**2 for x in (X, X+1) for j in (-1, 1))),
        odd_at_source=float(abs(v[X, X+1]-v[X+1, X])**2/2),
        central_counts=[float(np.sum(abs(a[central])**2)) for a in q],
        residual=float(np.sqrt(CELLS)*np.linalg.norm(err)),
    )


def follow(device, f, trials):
    """Ask the native holders about both addresses, without a terminal alignment."""
    source = strict(f)
    rows = []
    for trial in trials:
        raw = device.align(trial, inverse=True)
        overlap = float(abs(np.vdot(source, raw))**2)
        history = []
        for n in range(21):
            history.append(close(raw))
            if n < 20:
                device.advance(raw)
        rows.append(dict(source_sign=overlap, close=history))
    return rows


def experiment(chart, graph, f):
    boundary = guide.exterior(graph, guide.fields(f))
    device = Guide(chart["layers"], f)
    ref, zero = modes.reference(f)
    standard = [ref, device.release(ref), device.release(ref, 2)]
    panels = []
    late = None
    for setting in OFFSETS:
        k = pi + setting/1000
        pair = list(modes.candidates(f, k))
        if setting == 0:
            late = follow(device, f, pair)
        free, index, angle = modes.edge_reference(f, k, MESH)
        separated = [free, device.release(free), device.release(free, 2)]
        branches = [branch(device, v, standard, zero, separated) for v in pair]
        panels.append(dict(milliradians=setting, branches=branches, grid=MESH,
                           lower_index=index, grid_minimum=angle,
                           separated_angles=modes.continuum(f, k, MESH)))
    return dict(field=f, **boundary, reference_angle=zero, unfiltered=unfiltered(device, f),
                prepared=late, panels=panels, reading=meter.report(panels))


def read(mounted=False):
    chart, graph = guide.wiring(mounted)
    assert len(chart["layers"]) == modes.LENGTH
    return dict(
        **{k: chart[k] for k in ("release", "manifest_sha256", "archive_sha256", "seed",
                                 "level", "holders", "priorities", "layers")},
        probability_budget=meter.EPS,
        backgrounds=[experiment(chart, graph, f) for f in (-1, 0)],
        electron_rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
