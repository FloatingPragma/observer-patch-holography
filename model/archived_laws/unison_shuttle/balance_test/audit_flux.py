"""Cross-check the paired waits from both sealed neutral prefix copies.

Run after neutral.extract. The cache contains actual quadratures but
no opening averages. Verify their joint coefficients and standard error.
Supply the archive directory as a second argument to sum the actual
opening differences directly from receiver 1279 and check flux.json.
"""

from hashlib import sha256
import json
from math import fsum, sqrt
from pathlib import Path
import sys

import numpy as np

from ...chime import ports
from ...unison_loom import connection
from ...unison_weave import law as weave
from ..neutral import extract
from . import pairs
from .delivery import open_copy

HERE = Path(__file__).parent
END = 22


def build(geom, contrast, gains):
    """Native link drift and oriented corner weights, before each gain."""
    mesh = connection.Mesh(geom)
    edges = [[] for _ in geom["faces"]]
    for e, (i, j) in enumerate(mesh.ends):
        edges[i].append(e)
        edges[j].append(e)
    assert all(len(x) == 3 and x == sorted(x) for x in edges)
    B = np.zeros((len(mesh.ends), mesh.size))
    for sites, ids, backwards in mesh.rings:
        B[ids, sites[:, None]] = np.where(backwards, -2, 2) / ids.shape[1]
    assert np.all(np.count_nonzero(B, axis=1) == 2)
    port = weave.setup(geom)[-1]
    c = np.expm1(1j * np.sqrt(connection.S) * contrast / 2)[:, None, None]
    u = np.eye(5) + c * ports.P[port] + c.conj() * ports.Q[port]
    E = np.zeros_like(u)
    levels = [connection.central(E)]
    predicted = []
    for f in gains[: END - 1]:
        matrices, gradient = mesh.evaluate(u)
        predicted.append(quadrature(connection.channels(matrices)))
        u, E = mesh.step(u, E, f, gradient)
        levels.append(connection.central(E))
    change = np.diff(levels, axis=0)
    np.testing.assert_allclose(
        change, gains[: END - 1] - np.array(predicted) @ B.T, rtol=0, atol=1e-10
    )
    return np.asarray(edges), B, np.asarray(levels), np.asarray(predicted)


def quadrature(x):
    return (2 * x[..., 1] - 3 * x[..., 3]) / 5


def check(group, d, gains, reports, edges, B, E, predicted):
    b = np.zeros_like(E)
    expected = max_exposure = 0.0
    turns = intervals = 0
    for first, t, i, q in zip(d["first"], d["t"], d["i"], d["q"], strict=True):
        if group != "all" and int(group) != q:
            continue
        start = first - 1
        assert 0 <= start < t <= END
        addresses = edges[i]
        assert not gains[start : t - 1, addresses].any()
        intervals += 1
        for r in range(start, t):
            v = E[r, addresses] - E[start, addresses]
            square = float(v @ v)
            expected += square
            turns += 1
            max_exposure = max(max_exposure, square / (3 + square))
            b[r, addresses] += v
            b[start, addresses] -= v
    # Sum over copies first. For each edge the integrated kick at k
    # affects precisely those openings r with r > k.
    np.testing.assert_allclose(b.sum(axis=0), 0, rtol=0, atol=1e-11)
    loop = -np.cumsum(b[:0:-1], axis=0)[::-1] @ B
    np.testing.assert_allclose(
        [np.sum(b * E), np.sum(loop * predicted)], expected, rtol=1e-11, atol=1e-10
    )
    return dict(
        intervals=intervals,
        turns=turns,
        expected=expected,
        y_se=sqrt(3 * np.sum(b * b)),
        loop=float(np.sum(loop * reports)),
        loop_se=sqrt((39 / 25) * np.sum(loop * loop)),
        max_exposure=max_exposure,
    )


def openings(root, meta, d, edges, levels):
    info, tape, hands, digest = open_copy(root, 1279)
    assert digest == meta["manifest"]
    assert extract.fingerprint(extract.extract(info, tape)) == meta["prefix"]
    np.testing.assert_array_equal(hands[d["t"] - 1, d["j"]], d["sign"])
    y = (tape["lo"][:END] + tape["hi"][:END]) / 2
    values = {"0": [], "1": [], "-1": []}
    for first, t, i, q in zip(d["first"], d["t"], d["i"], d["q"], strict=True):
        start = first - 1
        for e in edges[i]:
            for r in range(start, t):
                v = levels[r, e] - levels[start, e]
                values[str(q)].append(v * (y[r, e] - y[start, e]))
    values["all"] = [x for group in values.values() for x in group]
    return {key: fsum(group) for key, group in values.items()}


def run(directory, runs=None):
    pins = json.loads((extract.HERE / "results.json").read_bytes())["histories"]
    waits = json.loads((HERE / "records.json").read_bytes())["histories"]
    histories = {}
    plan = sha256((HERE / "FLUX_PLAN.md").read_bytes()).hexdigest()
    if runs is not None:
        flux = json.loads((HERE / "flux.json").read_bytes())
        assert flux["plan"] == plan
        assert (
            flux["records"] == sha256((HERE / "records.json").read_bytes()).hexdigest()
        )
        errors = []
    for name in extract.NAMES:
        with np.load(directory / (name + ".npz"), allow_pickle=False) as source:
            data = dict(source)
        with np.load(HERE / "pairs" / (name + ".npz"), allow_pickle=False) as samples:
            d = dict(samples)
        meta = json.loads(str(data["meta"]))
        assert pins[name]["prefix"] == extract.fingerprint(data) == meta["prefix"]
        assert meta["manifest"] == pins[name]["manifest"] == waits[name]["manifest"]
        assert waits[name]["digest"] == pairs.digest(d)
        gains = data["gains"]
        setup = build(json.loads(str(data["geom"])), data["contrast"], gains)
        reports = quadrature(data["rates"][: END - 1])
        histories[name] = {
            g: check(g, d, gains, reports, *setup) for g in ("0", "1", "-1", "all")
        }
        if runs is not None:
            row = flux["histories"][name]
            assert row["manifest"] == meta["manifest"]
            measured = openings(
                runs / ("shuttle-L3-" + name), meta, d, setup[0], setup[2]
            )
            for g, label in (
                ("0", "single"),
                ("1", "positive"),
                ("-1", "negative"),
                ("all", "all"),
            ):
                target = row["meters"][label]["opening"]
                np.testing.assert_allclose(
                    measured[g], target["estimate"], rtol=0, atol=1e-8
                )
                np.testing.assert_allclose(
                    histories[name][g]["y_se"], target["se"], rtol=0, atol=1e-8
                )
                histories[name][g]["opening"] = measured[g]
                errors.append(abs(measured[g] - target["estimate"]))
    result = dict(plan=plan, histories=histories)
    if runs is not None:
        result.update(opening_rows=len(errors), max_opening_error=max(errors))
    return result


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
