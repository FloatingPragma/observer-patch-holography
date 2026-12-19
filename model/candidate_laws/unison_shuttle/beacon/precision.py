"""Numerical horizon of four conditional forecasts on receiver 0's L3 record."""

from hashlib import sha256
import json
from pathlib import Path
import platform
import sys

import numpy as np
import scipy
from scipy.stats import chi2, norm

from . import drive
from ..transit import surveys

HERE = Path(__file__).parent
PLAN = "d8eaa249ce9f82f6ed9106e651f4b1acc9dd22adea61cc6486f5c1569f4069ac"
METHODS = ("native", "independent", "spacing", "small")
CUTS = (0, *range(32, 257, 32), 320, 384, 448, 512, 560, 562, 750)
ALPHA = 0.01 / 300
Z = float(norm.isf(ALPHA / 2))


def observed(root):
    source, late = drive.extract(root, 0)
    _, tape, digest = surveys.open_survey(root, 0)
    assert digest == drive.SURVEY
    first = slice(drive.LAST)
    values = ((tape["lo"][first] + tape["hi"][first]) / 2, tape["rate"][first].copy())
    for x, y in zip(values, late, strict=True):
        np.testing.assert_array_equal(x[drive.FIRST :], y)
    return source, values


def shift(x, edge, method):
    if method not in METHODS:
        raise ValueError("unknown decoder")
    out = x.copy()
    if method == "spacing":
        out[edge] = np.nextafter(x[edge], np.copysign(np.inf, x[edge]))
    if method == "small":
        out[edge] += np.copysign(1e-12, x[edge])
    return out


def predict(source, method):
    geometry, x, f, edge = source
    independent = method == "independent"
    inputs = shift(x, edge, method)
    advance, u, e = drive.decoder(geometry, inputs, independent)
    initial = sha256(u.astype("<c16").tobytes()).hexdigest()
    electric, loops = [], []
    for gain in f:
        electric.append(drive.connection.central(e))
        trace, u, e = advance(u, e, gain)
        loops.append(trace)
    electric.append(drive.connection.central(e))
    if independent:
        loops.append(
            drive.reader.loops_and_gradient(drive.reader.layout(geometry), u)[0]
        )
    else:
        loops.append(
            drive.connection.channels(drive.connection.Mesh(geometry).loops(u))
        )
    info = dict(shift=float(inputs[edge] - x[edge]), initial=initial)
    return info, (np.array(electric), np.array(loops))


def first(values):
    def crossing(c):
        hits = np.flatnonzero(values > c)
        return int(hits[0] + 1) if hits.size else None

    return [crossing(c) for c in (0.1, 1.0, 10.0)]


def gap(x, y):
    squares = np.sum((x - y).reshape(len(x), -1) ** 2, axis=1) / 3
    values = np.sqrt(squares)
    return dict(
        single=first(values),
        prefix=first(np.sqrt(np.cumsum(squares))),
        labels=values.tolist(),
    )


def window(y, forecasts):
    fits = {}
    comparisons = {}
    p = forecasts["native"]
    for method, q in forecasts.items():
        error = y - q
        power = float(np.sum(error**2) / 3)
        tail = 2 * min(chi2.cdf(power, y.size), chi2.sf(power, y.size))
        fits[method] = dict(power=power, tail=float(tail))
        if method == "native":
            continue
        d = p - q
        strength = float(np.sqrt(np.sum(d**2) / 3))

        def z(residual):
            return float(np.sum(d * residual) / (3 * strength)) if strength else None

        comparisons[method] = dict(
            distance=strength,
            rms=float(strength / np.sqrt(y.size)),
            native=z(y - p),
            other=z(error),
        )
    return dict(count=y.size, fits=fits, comparisons=comparisons)


def compare(y, forecasts):
    rows = []
    assert len(y) == CUTS[-1]
    for a, b in zip(CUTS[:-1], CUTS[1:], strict=True):
        selected = {method: p[a:b] for method, p in forecasts.items()}
        rows.append(dict(labels=[a + 1, b], **window(y[a:b], selected)))
    gaps = {
        method: gap(forecasts["native"], p)
        for method, p in forecasts.items()
        if method != "native"
    }
    return dict(gaps=gaps, windows=rows)


def run(root):
    if sha256((HERE / "PRECISION_PLAN.md").read_bytes()).hexdigest() != PLAN:
        raise ValueError("changed plan")
    source, values = observed(root)
    info = {}
    forecasts = {}
    for method in METHODS:
        info[method], forecasts[method] = predict(source, method)
    out = dict(
        plan=PLAN,
        manifest=drive.SURVEY,
        inputs=drive.digest(source),
        versions=dict(
            machine=platform.machine(),
            numpy=np.__version__,
            scipy=scipy.__version__,
            python=platform.python_version(),
        ),
        alpha=ALPHA,
        critical=Z,
        decoders=info,
    )
    for k, name in enumerate(("electric", "loop")):
        out[name] = compare(values[k], {m: x[k] for m, x in forecasts.items()})
    return out


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=1, allow_nan=False))
