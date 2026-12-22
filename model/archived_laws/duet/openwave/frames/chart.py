"""Fit only the three local angles. Predict one closed route and free detector tags."""

import gzip
from hashlib import sha256
from itertools import pairwise
import json
from math import acos, sqrt
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet.receipts import same
from ...geometry import ball
from . import forecast, launch, survey

OUT = Path(__file__).with_suffix(".json")
PORTS = sorted(set(forecast.PORT))
D = sqrt(5) / 3


def tangent(x, y):
    t = y - (x @ y) * x
    return t / np.linalg.norm(t)


def parallel(x, y):
    """Restrict this map to x's tangent plane in the ambient four-space."""
    return np.eye(4) - np.outer(x + y, y) / (1 + x @ y)


def local_axes(cal):
    """Express each measured generator's axis in home 0 readout coordinates."""
    x, y, turns = cal
    L = [survey.generator(turns[p, 1])[0] for p in PORTS]
    gram = np.array([[survey.cosine(a, b) for b in L] for a in L])
    # L_a L_b = b a^T - (a dot b) I, in orthonormal coordinates.
    # Contracting against one launch fixes all axes up to one overall sign.
    i = int(np.argmax([y @ a @ a @ x + 1 for a in L]))
    norm = sqrt(1 + y @ L[i] @ L[i] @ x)
    assert norm > 0.5
    axes = np.column_stack(
        [(L[i] @ b + gram[i, j] * np.eye(3)) @ x / norm for j, b in enumerate(L)]
    )
    np.testing.assert_allclose(
        gram, np.eye(3) * (1 + 1 / sqrt(5)) - 1 / sqrt(5), atol=1e-11, rtol=0
    )
    for b, v in zip(L, axes.T, strict=True):
        assert np.linalg.norm(b @ v) < 1e-11
    metric = np.linalg.inv(axes).T @ gram @ np.linalg.inv(axes)
    np.testing.assert_allclose(x @ metric, y, atol=1e-11, rtol=0)
    for u in turns.values():
        np.testing.assert_allclose(u.T @ metric @ u, metric, atol=1e-11, rtol=0)
    return axes, gram, metric


def connection(n, adj, cal):
    axes, gram, metric = local_axes(cal)
    # Fit with a single angle at home 0 and check the other 59.
    c = float(gram[0, 1])
    k = (2 - (2 / 3) / ((1 - D) * (1 - c))) / (1 - D)
    assert abs(k - 0.75) < 1e-11
    points = np.column_stack((sqrt(k) * n, sqrt(1 - k) * np.ones(20)))
    frames, links = [], {}
    for i, neighbours in enumerate(adj):
        by_port = {
            forecast.PORT[forecast.PAIRS.index(sorted([i, j]))]: j for j in neighbours
        }
        t = np.column_stack([tangent(points[i], points[by_port[p]]) for p in PORTS])
        np.testing.assert_allclose(t.T @ t, gram, atol=1e-11, rtol=0)
        f = t @ np.linalg.inv(axes)
        # Same orientation throughout. Reversing every frame changes no link.
        if np.linalg.det(np.column_stack((points[i], f))) < 0:
            f = -f
        frames.append(f)
    for a, b in forecast.PAIRS:
        for i, j in ((a, b), (b, a)):
            u = np.linalg.pinv(frames[j]) @ parallel(points[i], points[j]) @ frames[i]
            np.testing.assert_allclose(u.T @ metric @ u, metric, atol=1e-10, rtol=0)
            assert abs(np.linalg.det(u) - 1) < 1e-10
            links[i, j] = u
        np.testing.assert_allclose(
            links[a, b] @ links[b, a], np.eye(3), atol=1e-10, rtol=0
        )
    return k, links


def circle(n, k):
    points = np.column_stack((sqrt(k) * n, sqrt(1 - k) * np.ones(20)))
    loop = np.eye(4) - np.outer(points[0], points[0])
    for a, b in pairwise(survey.FACE):
        loop = parallel(points[a], points[b]) @ loop
    a = (1 + D) / 2
    radial = sqrt(1 - k * a) - a * sqrt(1 - k)
    return dict(
        curvature=k,
        rim_cosine=1 - (2 / 3) / ((1 - D) * (2 - k * (1 - D))),
        split_cosine=(radial**2 - 1 / 18) / (radial**2 + 1 / 9),
        edge=acos(1 - k * (1 - D)) / sqrt(k),
        next=acos(1 - 2 * k / 3) / sqrt(k),
        trace=float(np.trace(loop)),
        angle=acos((np.trace(loop) - 1) / 2),
    )


def geometric(links):
    def predict(cal, word, path):
        x, y, turns = cal
        v = x.copy()
        edges = iter(pairwise(path))
        for p, s, _, moved in word:
            v = turns[p, s] @ v
            if moved:
                a, b = next(edges)
                assert forecast.PORT[forecast.PAIRS.index(sorted([a, b]))] == p
                v = links[a, b] @ v
        # The last cancellation is a calibrated local read, not a geodesic step.
        assert next(edges, None) is None
        out = float((1 + y @ v) / 2)
        assert -1e-10 <= out <= 1 + 1e-10
        return min(max(out, 0.0), 1.0)

    return predict


def compare(target, n, cal, links):
    raw = gzip.decompress(target.read_bytes())
    sample = json.loads(raw)
    assert len(sample) == n
    outputs = {}
    for a in (0, 13):
        rows = []
        for _, log, native in sample:
            r = forecast.follow(log, a, cal, geometric(links))
            p, q = r["predicted"][0], r["predicted"][-1]
            assert abs(native[r["slot"]] - p) < 1e-10
            rows.append((p, q, int(r["tag"] == 4)))
        p, q, out = np.array(rows).T
        accepted = np.where(out, p, 1 - p)
        other = np.where(out, q, 1 - q)
        assert np.min(accepted) > 0 and np.min(other) > 0
        outputs[str(a)] = dict(
            tag4=int(sum(out)),
            internal_loss=float(sum((out - p) ** 2)),
            chart_loss=float(sum((out - q) ** 2)),
            excess=float(sum((out - q) ** 2 - (out - p) ** 2)),
            predicted_excess=float(sum((q - p) ** 2)),
            conditional_sd=sqrt(float(4 * sum((q - p) ** 2 * p * (1 - p)))),
            log_likelihood_gain=float(np.log(accepted / other).sum()),
        )
    return dict(sha256=sha256(raw).hexdigest(), count=n, origins=outputs)


def second_direction(records, cal, links):
    """Test the component transverse to 0→1, using the axes of 0→6 and 1→2."""
    axes, _, g = local_axes(cal)
    a, b = (axes[:, PORTS.index(p)] for p in (1, 0))
    u = b - a * (a @ g @ b)
    norm = u @ g @ u
    proposed = float(u @ g @ links[0, 1] @ u / norm)
    assert abs(proposed + (1 + sqrt(5)) / 4) < 1e-10

    def inverse(i):
        return np.linalg.inv(survey.contrast(records[f"base_{i}"]))

    def transverse(i, k, j):
        edge = survey.contrast(records[f"hold_{i}_{k}"]) @ inverse(i)
        other = survey.contrast(records[f"hold_{i}_{j}"]) @ inverse(i)
        e = survey.generator(edge)[0]
        v = survey.generator(other)[0]
        t = v - survey.cosine(e, v) * e
        return t / sqrt(survey.cosine(t, t))

    first, last = transverse(0, 1, 6), transverse(1, 0, 2)
    measured = {}
    for label in ("step", "step_wait", "move_0_1"):
        transfer = survey.contrast(records[label]) @ inverse(0)
        carried = transfer @ first @ np.linalg.inv(transfer)
        measured[label] = survey.cosine(last, carried)
    assert abs(measured["step"] - 1) < 1e-10
    for label in ("move_0_1", "step_wait"):
        assert abs(measured[label] - sqrt(3) / 2) < 1e-10
    return dict(chart=proposed, **measured)


def calibration():
    records = json.loads(survey.OUT.read_text())["1"]["records"]
    cal = forecast.calibration(records)
    _, adj, n = ball.bearings()
    k, links = connection(n, adj, cal)
    charts = [circle(n, v) for v in (1 - 4.5 * (1 - D) ** 2, k, 1.0)]
    loop = np.eye(3)
    for pair in pairwise(survey.FACE):
        loop = links[pair] @ loop
    base = survey.contrast(records["base_0"])
    actual = survey.contrast(records["compensated"])
    prediction = loop @ base
    tr = charts[1]["trace"]
    assert abs(np.trace(loop) - tr) < 1e-10
    assert abs(tr - 3) > 0.5
    bound = (3 - tr) / (2 * np.sum(abs(np.linalg.inv(base))))
    assert np.max(abs(actual - prediction)) / 2 >= bound
    assert np.max(abs(actual - base)) < 1e-10
    b = sqrt(2 * (1 + 1 / sqrt(5)) / 3)
    split = sqrt((1 + D) / 2)
    assert b > split and abs(b - split / sqrt(1 - k + k * split**2)) < 1e-11
    return (
        cal,
        links,
        dict(
            charts=charts,
            impact=b,
            split=split,
            lapse_max=split / b,
            star_ratio=charts[1]["next"] / charts[1]["edge"],
            transverse=second_direction(records, cal, links),
            max_entry_lower_bound=float(bound),
            predicted_loop=((1 + prediction) / 2).tolist(),
            actual_loop=((1 + actual) / 2).tolist(),
        ),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    cal, links, report = calibration()
    report["first"] = compare(launch.OUT, launch.N, cal, links)
    report["second"] = compare(launch.SECOND, launch.HOLDOUT, cal, links)
    return report


def verify():
    value = collect()
    if not same(value, json.loads(OUT.read_text())):
        raise ValueError("Chart comparison changed")
    return value


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
