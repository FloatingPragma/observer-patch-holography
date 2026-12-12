"""Estimate the two correlations from independently acquired single receivers."""

import json
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ...row_23.released_onset.compare import read
from ..visibility_calibration.measure import HERE as OPTICS, OWNERS, matrices, Inference

HERE = Path(__file__).parent
N = 1025


def contrasts(z, receiver, sender, announce):
    # +Z means unchanged. The third report is either a classical
    # calibration bit, with both strata retained, or unavailable.
    a = 1 if sender < 3 - receiver - sender else 2
    r = z[receiver]
    c = (r[:, [0, 3 - a]] - r[:, [a, 3]]) / 2
    if not announce:
        c = c.mean(axis=1, keepdims=True)
    return np.stack([c.real, c.imag], axis=-1)


def settings(z, i, j, announce):
    turns = np.stack(
        [contrasts(z, i, j, announce), contrasts(z, j, i, announce)], axis=-2
    )
    d = np.argmax(abs(turns), axis=-1)
    chosen = np.take_along_axis(turns, d[..., None], axis=-1)[..., 0]
    signed = np.where(chosen >= 0, d + 1, -d - 1)
    # The absolute turn length is the trace distance between the two
    # conditional dressed qubits. No particular output state is required.
    return signed, abs(chosen), np.linalg.norm(turns, axis=-1)


def summarize(z, pred, i, j, announce):
    d, corr, opt = settings(z, i, j, announce)
    f = corr.mean(axis=(1, 2))
    estimated = settings(pred, i, j, announce)[1].mean(axis=(1, 2))
    assert max(abs(estimated - f)) < 5e-9
    assert min(abs(f - 0.5)) > 1e-8
    passed = np.flatnonzero(f > 0.5)
    first = int(passed[0]) if len(passed) else None
    peak = int(f.argmax())
    selected = sorted({0, 11, 64, peak, N - 1, *map(int, passed[:1])})
    return dict(
        announce=announce,
        first=first,
        peak=peak,
        failures=N - len(passed),
        # Optimal over local equatorial axes, still only two comparisons.
        best_continuous=round(float(opt.mean(axis=(1, 2)).max()), 10),
        predicted_max_error=round(float(max(abs(estimated - f))), 11),
        tests=[
            dict(
                n=n,
                axes=d[n].tolist(),
                bound=round(float(f[n]), 11),
                sharp_success=((1 + corr[n]) / 2).round(11).tolist(),
                best_qubit_success=((1 + opt[n]) / 2).round(11).tolist(),
            )
            for n in selected
        ],
    )


def survey():
    vis = json.loads((OPTICS / "visibility.json").read_text())
    x, y, _ = matrices(vis)
    ids = [vis["seams"].index(pair) for pair in OWNERS]
    model = Inference(x, np.trace(y), 1.16e-10)
    predicted = model.response(ids, N)[1]
    z, field = read()
    assert z.shape == (3, N, 4)
    assert np.max(abs(z - predicted)) < 4e-9
    graph = np.zeros((80, 80))
    for a, b in vis["seams"]:
        graph[a, b] = 1
    distance = shortest_path(graph, directed=False)
    for i, j in combinations(range(3), 2):
        opening = int(np.flatnonzero(abs(field[:, i, j]) > 1e-10)[0])
        for announce in (False, True):
            result = summarize(z, predicted, i, j, announce)
            yield dict(
                pair=[i, j],
                closest_enrolled=int(distance[np.ix_(OWNERS[i], OWNERS[j])].min()),
                first_electric=opening,
                **result,
            )
