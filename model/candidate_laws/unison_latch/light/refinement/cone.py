"""A sufficient geometric past for unshifted Latch closes."""

import json
from pathlib import Path

import numpy as np

from ....unison_reply import packet
from ... import acquire as original
from .. import ordinary as coarse
from . import acquire, chart, holdout, ordinary

OUTPUT = Path(__file__).with_suffix(".json")
PAD = 1e-12


def bins(distances, advance):
    """Include an unresolved boundary in the earlier bin."""
    if advance <= 0 or not np.isfinite(advance):
        raise ValueError("nonpositive or invalid angular advance")
    return 1 + np.ceil(np.maximum(0, distances / advance - PAD)).astype(int)


def geometry(info):
    """Use supplied bearings and the longest side. No transfer graph search."""
    edges, directions = chart.bearings(info)
    chord = np.linalg.norm(directions[:, None] - directions[None, :], axis=2)
    left, right = edges.T
    alpha = 2 * np.arcsin(chord[left, right].max() / 2)
    distance = 2 * np.arcsin(chart.RHO * chord / 2)
    advance = distance[left, right].max()
    nearest = distance[edges].min(axis=1)
    vertex = bins(nearest, advance)
    previous = bins(nearest, chart.STEP / 2 ** info["level"])
    return dict(
        alpha=float(alpha),
        advance=float(advance),
        vertex=vertex,
        cone=chart.contact_bins(vertex, edges),
        original=chart.contact_bins(previous, edges),
    )


def comparisons(info, masks):
    """Audit the geometry independently against every pair of graph addresses."""
    control = chart.maps(info)
    np.testing.assert_array_equal(masks["original"], control["seam"])
    report = {k: masks[k] for k in ("alpha", "advance")}
    for name, base in (("cone", "graph"), ("vertex", "ring"), ("original", "graph")):
        gap = control[base] - masks[name]
        report[name] = dict(
            total=gap.size,
            extra=int((gap > 0).sum()),
            missing=int((gap < 0).sum()),
            largest_lead=int(gap.max()),
        )
    return control["graph"], report


def counts(b, g, writes):
    """Count uses of opening pairs and gain records across target writes."""
    w = np.arange(1, writes + 1)[:, None]
    cone = np.maximum(0, w - b + 1)
    graph = np.maximum(0, w - g + 1)
    return dict(
        earlier_sources=int((b < g).sum()),
        later_sources=int((b > g).sum()),
        allowed=int(cone.sum()),
        extra=int(np.maximum(0, cone - graph).sum()),
        missing=int(np.maximum(0, graph - cone).sum()),
    )


def inputs(info, t):
    if info["level"]:
        return ordinary.inputs(info, t["lo"], t["hi"], t["lab"])
    visible = {k: t[k] for k in ("lo", "hi", "lab")}
    mesh, _, offers, gains, local = coarse.inputs(info, visible, 1.0)
    return ordinary.Inputs(mesh, coarse.HOME, offers, gains, local)


def reconstruct(data, masks):
    """The close channel and incidence distances are absent from this interface."""
    b = masks["cone"][:, data.target]
    prior = masks["original"][:, data.target]
    result = {
        "cone": ordinary.series(data, b),
        "past": ordinary.series(data, (b > 0).astype(int)),
        "delayed": ordinary.series(data, b + (b > 0)),
    }
    result["original"] = (
        result["cone"] if np.array_equal(b, prior) else ordinary.series(data, prior)
    )
    return result


def history(info, t, layouts):
    level = info["level"]
    if not info["passes"]:
        return dict(level=level, writes=0)
    masks = geometry(info)
    data = inputs(info, t)
    predicted = reconstruct(data, masks)
    actual = t["close"][:, data.target]
    summary = {k: ordinary.scores(v, actual) for k, v in predicted.items()}
    # Secondary check of long-run numerical error. Never changes a score.
    arithmetic = None
    if summary["past"]["first_miss"] is not None:
        arithmetic = ordinary.scores(ordinary.matched_arithmetic(info, data), actual)
    # No comparison with graph distances until after the forecasts.
    graph, overview = comparisons(info, masks)
    if layouts.setdefault(str(level), overview) != overview:
        raise ValueError("layout changed within level")
    b = masks["cone"][:, data.target]
    g = graph[:, data.target]
    return dict(
        level=level,
        contact=data.target,
        homes=data.mesh.pair[data.target].tolist(),
        writes=len(actual),
        coverage=counts(b, g, len(actual)),
        score=summary,
        unrestricted_native_diagnostic=arithmetic,
        vs_past=ordinary.scores(predicted["cone"], predicted["past"]),
        recorded=actual.tolist(),
        predictions={k: v.tolist() for k, v in predicted.items()},
    )


def controls(phase):
    if phase == "holdout":
        yield from holdout.load()
    elif phase == "fit":
        for arm, _, r in original.load(phase):
            if arm[-1] is None:
                yield arm[3], r
    else:
        for (seed, edge, sign), _, r in acquire.load(phase):
            if edge == -1 and sign == 0:
                yield seed, r


def report():
    layouts = {}
    groups = {}
    for phase in ("fit", "point", "aperture", "fine", "holdout"):
        book, data = (original if phase == "fit" else acquire).paths(phase)
        rows = [
            dict(opening=seed, **history(info, tape, layouts))
            for seed, (info, tape, _) in controls(phase)
        ]
        groups[phase] = dict(
            receipt=packet.digest(book),
            data=packet.digest(data),
            histories=rows,
        )
    return dict(
        status="Unshifted Latch histories. Geometric support only.",
        tolerance=ordinary.TOL,
        rho=chart.RHO,
        ratio_padding=PAD,
        layouts=layouts,
        campaigns=groups,
    )


if __name__ == "__main__":
    OUTPUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
