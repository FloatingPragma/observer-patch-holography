"""One unshifted Latch delivery at a time, including long histories."""

import json
from math import sqrt
from pathlib import Path
from typing import NamedTuple

import numpy as np

from ....chime import ports, sphere
from ....unison_loom import connection, reader
from ....unison_reply import front, packet
from ..ordinary import TOL, cone
from . import acquire, chart

OUTPUT = Path(__file__).with_suffix(".json")
TARGETS = {1: (61, 8, 11), 2: (60, 18, 33)}


class Inputs(NamedTuple):
    mesh: reader.Layout
    target: int
    opening: np.ndarray
    gains: np.ndarray
    local: np.ndarray


def inputs(info, lo, hi, visits):
    """Read the L0 quantities with the actual home count and detector address."""
    mesh = reader.layout(info)
    target, left, right = TARGETS[info["level"]]
    if tuple(mesh.pair[target]) != (left, right):
        raise ValueError("detector address")
    words = sphere._codes(info).reshape(mesh.n, len(lo), 3).transpose(1, 0, 2)
    gains = front._gains(mesh, words.astype(int), visits)
    return Inputs(
        mesh,
        target,
        np.stack([lo[0], hi[0]]),
        gains,
        np.column_stack([lo[:, target], hi[:, target]]),
    )


def entrance(data, keep):
    lo, hi = data.opening[:, keep]
    x, z = (lo + hi) / 2, (lo - hi) / 2
    turn = np.zeros(len(keep))
    turn[keep] = z * np.sqrt((1 + 1 / (x * x + z * z)) / 3)
    links = reader.pulses(ports.H[data.mesh.port], turn)
    return links, np.zeros_like(links)


def step(mesh, state, gain, last=False):
    links, momentum = state
    _, force = reader.loops_and_gradient(mesh, links)
    updated = momentum + (gain[:, None, None] * reader.Y - force / 3)
    return (links if last else links @ reader.drift(updated)), updated


def close(data, j, before, after):
    k = data.target
    incoming = before[k, :3, :3].trace().imag
    lo, hi = data.local[j]
    x, z = (lo + hi) / 2 - incoming, (lo - hi) / 2
    g = data.gains[j, k]
    ratio = sqrt(
        1 + (1 + 2 * abs(incoming) - g * g - 2 * incoming * g) / (x * x + z * z)
    )
    return float(after[k, :3, :3].trace().imag + x * ratio)


def predict(data, bins, w, prefix=None):
    """Forecast write w. A cached prefix ends before any excluded input."""
    start = 0
    if prefix is None:
        state = entrance(data, cone(bins, w, "chart"))
    else:
        start = w - int(bins.max())
        state = prefix
    for j in range(start, w):
        allowed = cone(bins, w - j - 1, "chart")
        gain = np.where(allowed, data.gains[j], 0)
        before = state[1]
        state = step(data.mesh, state, gain, last=j == w - 1)
    return close(data, w - 1, before, state[1])


def series(data, bins):
    """Cache only complete layers. A different mask starts a separate series."""
    if not np.array_equal(np.flatnonzero(bins <= 0), [data.target]):
        raise ValueError("only the local contact can supply the current gain")
    width = int(bins.max())
    prefix = None
    result = []
    for w in range(1, len(data.gains) + 1):
        if w == width:
            prefix = entrance(data, bins <= w)
        elif w > width:
            prefix = step(data.mesh, prefix, data.gains[w - width - 1])
        result.append(predict(data, bins, w, prefix))
    return np.array(result)


def matched_arithmetic(info, data):
    """Numerical diagnostic only. Unrestricted past, native matrix ordering."""
    mesh = connection.Mesh(info)
    np.testing.assert_array_equal(mesh.ends, data.mesh.pair)
    lo, hi = data.opening
    x, z = (lo + hi) / 2, (lo - hi) / 2
    r2 = x * x + z * z
    incoming = z / np.sqrt(r2) * np.sqrt(r2 + 1)
    c = np.expm1(1j * (np.sqrt(1 / 3) * (incoming - (-incoming)) / 2))[:, None, None]
    port = data.mesh.port
    links = np.eye(5) + c * ports.P[port] + c.conj() * ports.Q[port]
    momentum = np.zeros_like(links)
    result = []
    for j, gain in enumerate(data.gains):
        before = momentum
        links, momentum = mesh.step(links, before, gain)
        result.append(close(data, j, before, momentum))
    return np.array(result)


def scores(prediction, actual):
    error = abs(prediction - actual)
    if not np.isfinite(error).all():
        raise ValueError("nonfinite close")
    missed = np.flatnonzero(error > TOL)
    return dict(
        hits=int(len(error) - len(missed)),
        max_error=float(error.max()),
        first_miss=int(missed[0] + 1) if len(missed) else None,
    )


def check_late_inputs(data, graph, seam, aperture, actual):
    """Diagnose the L2 misses. Score against recorded closes, never a twin."""
    late = np.flatnonzero(seam > graph)
    if not len(late):
        return None
    if not ((graph[late] == 2) & (seam[late] == 3)).all():
        raise ValueError("different missing layer")
    errors = abs(aperture - actual)
    lost = np.flatnonzero(np.any(data.gains[:-2, late], axis=1)) + 3
    single = {}
    for source in late:
        bins = graph.copy()
        bins[source] = 3
        single[str(source)] = predict(data, bins, 2) - float(actual[1])
    return dict(
        errors_on_write_two_omitting_one_source=single,
        writes_missing_nonzero_gain=lost.tolist(),
        aperture_misses=(np.flatnonzero(errors > TOL) + 1).tolist(),
        smallest_miss=float(errors[errors > TOL].min())
        if (errors > TOL).any()
        else None,
    )


def history(info, tape):
    data = inputs(info, tape["lo"], tape["hi"], tape["lab"])
    maps = chart.maps(info)
    point = data.target
    graph = maps["graph"][:, point]
    seam = maps["seam"][:, point]
    predictions = {
        "past": series(data, (graph > 0).astype(int)),
        "graph": series(data, graph),
        "inner": series(data, graph + (graph > 0)),
    }
    predictions["aperture"] = (
        predictions["graph"] if np.array_equal(graph, seam) else series(data, seam)
    )
    actual = tape["close"][:, point]
    check = {k: scores(p, actual) for k, p in predictions.items()}
    if check["past"]["first_miss"] is not None:
        predictions["matched_arithmetic"] = matched_arithmetic(info, data)
        check["matched_arithmetic"] = scores(predictions["matched_arithmetic"], actual)
    return dict(
        level=info["level"],
        contact=point,
        homes=data.mesh.pair[point].tolist(),
        writes=len(actual),
        extra_sources=int(np.count_nonzero(seam < graph)),
        delayed_sources=np.flatnonzero(seam > graph).tolist(),
        diagnostic=check_late_inputs(
            data, graph, seam, predictions["aperture"], actual
        ),
        scores=check,
        vs_past={
            k: scores(predictions[k], predictions["past"])
            for k in ("graph", "aperture", "inner")
        },
        readings={
            "recorded": actual.tolist(),
            **{k: p.tolist() for k, p in predictions.items()},
        },
    )


def campaign(phase):
    """Other preparations enter only the separate sign audit."""
    records, signs = [], []
    for (seed, source, sign), _, (info, t, h) in acquire.load(phase):
        if not sign:
            if source != -1:
                raise ValueError("expected unshifted control")
            records.append(dict(opening=seed, **history(info, t)))
            reference = h
            continue
        if records[-1]["opening"] != seed:
            raise ValueError("unmatched opening")
        count = min(len(reference), len(h))
        changed = np.flatnonzero((reference[:count] != h[:count]).any(axis=1))
        if len(changed) or len(reference) != len(h):
            signs.append(
                dict(
                    opening=seed,
                    source=source,
                    sign=sign,
                    shifted_writes=len(h),
                    first_sign_change=int(changed[0] + 1) if len(changed) else None,
                )
            )
    return dict(
        receipt=packet.digest(acquire.paths(phase)[0]),
        histories=records,
        shifted_sign_or_length_changes=signs,
    )


def report():
    return dict(
        tolerance=TOL,
        status="Unshifted Latch deliveries, retrospective conditional reconstruction",
        campaigns={name: campaign(name) for name in ("point", "aperture", "fine")},
    )


if __name__ == "__main__":
    OUTPUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
