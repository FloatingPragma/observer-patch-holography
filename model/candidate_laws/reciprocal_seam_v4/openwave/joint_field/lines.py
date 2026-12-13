"""Test the complete inherited field seen on two motion links and a common receiver."""

from fractions import Fraction as F
from math import lcm
from hashlib import sha256

import numpy as np
import sympy as sp

from ...source import check_chart
from ...research.free_records.box import cli
from ...research.observer_clock.action import source
from .first import bank

LINKS = ((0, 3), (10, 11), (10, 13))
RANK = 26
SIZE = 2 * RANK - 1
PRIME = 1000003


def gram(trace):
    # U_i U_j = sum U_{i+j-2k} on the Chebyshev basis of the second kind.
    return [
        [sum(trace[i + j - 2 * k] for k in range(min(i, j) + 1)) for j in range(RANK)]
        for i in range(RANK)
    ]


def residue(h):
    # A nonzero determinant at any admissible prime certifies exact full rank.
    v = [
        [int(x.numerator) * pow(int(x.denominator), -1, PRIME) % PRIME for x in row]
        for row in h
    ]
    r = 1
    for i in range(RANK):
        assert v[i][i] != 0
        r = r * v[i][i] % PRIME
        pivot = pow(v[i][i], -1, PRIME)
        for j in range(i + 1, RANK):
            f = v[j][i] * pivot % PRIME
            v[j] = [(a - f * b) % PRIME for a, b in zip(v[j], v[i], strict=True)]
    return r


def predict(traces):
    rr, ra, rb = [gram(t) for t in traces]
    certificates = [residue(h) for h in (rr, ra, rb)]
    scale = lcm(*(int(z.denominator) for t in traces for z in t))
    m = sp.Matrix([[int(z * scale) for z in row] for row in rr]).to_DM()
    b = sp.Matrix([int(row[0] * scale) for row in ra]).to_DM()
    top, bot = m.solve_den(b)
    c = [int(z) for z in top.to_Matrix()]
    # Amplification of independent errors in the first held value from RB alone.
    factor = F(sum(abs(v) for v in c), abs(int(bot)))
    prediction = [
        F(
            sum(int(z * scale) * v for z, v in zip(row, c, strict=True)),
            int(bot) * scale,
        )
        for row in rb
    ]
    return prediction, certificates, factor


def finite(chart, indices, law, weights):
    # Use only the 26 independently calibrated frequencies. Neither the
    # fitted amplitudes nor the target trace enter that input.
    w = np.arccos(1 - np.linalg.eigvalsh(bank(chart))[-RANK:] / 2)
    length = 512
    x = np.sin(np.outer(np.arange(1, length + 1), w))
    sigma = np.linalg.svd(x, compute_uv=False)[-1]
    error = 1e-7
    bound = np.sqrt(length) * error / sigma
    n, m = law
    kick = np.array(
        [[row.get(j, 0) for j in range(len(chart.seams))] for row in n], float
    )
    write = np.array(
        [[row.get(j, 0) for row in m] for j in range(len(chart.seams))], float
    )

    def pulse(j):
        e = np.zeros(len(chart.seams))
        b = kick[:, j].copy()
        values = []
        for _ in range(length):
            b -= kick @ e
            e += write @ b
            values.append(e[indices])
        return np.array(values)

    observed = pulse(indices[0])
    np.testing.assert_allclose(observed, x @ weights[:3].T, rtol=0, atol=1e-12)
    # Independent bounded rounding on each reported amplitude.
    rounded = np.rint(observed / (2 * error)) * (2 * error)
    fit = np.linalg.lstsq(x, rounded, rcond=None)[0].T
    assert abs(fit - weights[:3]).max() < bound
    r, a, b = fit
    assert np.min(abs(fit)) > bound
    predicted = a * b / r
    radius = (bound * (abs(a) + abs(b) + abs(predicted)) + bound**2) / (abs(r) - bound)
    assert np.all(abs(predicted) > radius)
    held = pulse(indices[1])[:, 2]
    residual = max(abs(held - x @ predicted))
    assert residual < sum(radius) < 0.00044
    # Resolution control in the class of free sine coefficients at the same frequencies.
    _, singular, directions = np.linalg.svd(x[:128], full_matrices=False)
    direction = directions[-1]
    i = 20
    delta = direction * (weights[1, i] / direction[i])
    assert abs(weights[1, i] - delta[i]) < 1e-18
    early = max(abs(x[:128] @ delta))
    late = max(abs(x[128:] @ delta))
    assert early < error and late > 2 * error
    return dict(
        counts=length,
        absolute_error=error,
        least_singular_value=float(sigma),
        coefficient_bound=float(bound),
        held_error_bound=float(sum(radius)),
        held_rounded_max_error=float(residual),
        held_first_prediction=float(x[0] @ predicted),
        measured_sine_coefficients=fit.tolist(),
        predicted_AB=predicted.tolist(),
        AB_radii=radius.tolist(),
        control=dict(
            ticks=128,
            least_singular_value=float(singular[-1]),
            removed_line=i + 1,
            max_early_change=float(early),
            max_later_change=float(late),
        ),
    )


def read(mounted=False):
    info = check_chart(mounted)
    chart = source.sphere_chart(
        f"level1-seed{source.SEED}", "registered", *source.archive(1)
    )
    law = source.face_step(chart)
    indices = [chart.index[ab] for ab in LINKS]
    assert len(chart.owners) == 80 and len(chart.seams) == 105 and chart.faces == 27
    assert len(chart.seams) - len(chart.owners) + 1 == RANK

    def pulse(j, count):
        # Start with zero electric difference and a signed initial face pair.
        e = [F(0)] * len(chart.seams)
        b = [row.get(j, F(0)) for row in law[0]]
        reports = [[] for _ in LINKS]
        for _ in range(count):
            e, b = source.advance(law, e, b)
            assert not any(chart.divergence(e).values())
            for trace, idx in zip(reports, indices, strict=True):
                trace.append(e[idx])
        return reports

    traces = pulse(indices[0], SIZE)
    assert [v[0] for v in traces[1:]] == [F(2, 87), -F(2, 87)]
    prediction, certificates, factor = predict(traces)
    held = pulse(indices[1], RANK)[2]
    assert prediction == held
    assert not any(row.get(chart.index[(0, 16)]) for row in law[0])

    # Distinct preparation. Supply a terminal charge write on one motion
    # edge, hold the charge fixed, and read differences at 0 for 51 more counts.
    written = []
    for j, trace in zip(indices[1:], traces[1:], strict=True):
        e = [F(3 * int(i == j)) for i in range(len(chart.seams))]
        b = [F(0)] * chart.faces
        charge = chart.divergence(e)
        y = []
        for t in trace:
            last = e[indices[0]]
            e, b = source.advance(law, e, b)
            assert chart.divergence(e) == charge
            diff = e[indices[0]] - last
            assert diff == -3 * t
            y.append(float(diff))
        written.append(y)
    # Independent modal display, kept outside the exact inverse.
    n, m = law
    matrix = np.array(
        [[col.get(j, 0) for col in m] for j in range(len(chart.seams))], float
    )
    k = matrix @ np.array(
        [[row.get(j, 0) for j in range(len(chart.seams))] for row in n], float
    )
    vals, v = np.linalg.eigh(k)
    assert max(abs(vals[:-RANK])) < 1e-12
    vals = vals[-RANK:]
    assert vals.min() > 0 and vals.max() < 1
    w = np.arccos(1 - vals / 2)
    assert np.diff(w).min() > 0.001
    r, a, b = v[indices, -RANK:]
    weights = vals / np.sin(w) * np.array([r * r, r * a, r * b, a * b])
    assert np.min(abs(weights)) > 0
    for row, t in zip(weights, [*traces, held], strict=True):
        y = np.sin(np.outer(np.arange(1, len(t) + 1), w)) @ row
        np.testing.assert_allclose(y, np.array(t, float), rtol=0, atol=1e-13)
    rows = np.column_stack((vals, w, weights.T))
    return dict(
        level1=info,
        links=[list(e) for e in LINKS],
        prime=PRIME,
        determinants=certificates,
        traces_sha256=[
            sha256(" ".join(map(str, t)).encode()).hexdigest() for t in traces
        ],
        calibration_ticks=SIZE,
        first_held_RB_error_factor=float(factor),
        written_differences=written,
        held_ticks=RANK,
        held=[str(x) for x in held],
        modal_columns=["lambda", "radians_per_count", "RR", "RA", "RB", "AB"],
        lines=rows.tolist(),
        calibrated=finite(chart, indices, law, weights),
        smallest_gap=float(np.diff(w).min()),
        smallest_shared_sine_weight=float(abs(weights[1:3]).min()),
        smallest_hold_weight=float(abs(weights[3]).min()),
    )


if __name__ == "__main__":
    cli(read, __file__)
