"""Calibrate a release on harmonic fields independently of galaxy readings."""

from math import pi, sqrt

import numpy as np

from ...row_26.free_attraction.dipole.measure import analyze, settings
from ..star_source import chart


def projections(row, medium, rate, angle):
    xy = np.column_stack([row["inward"], row["transverse"]])
    u = np.array([np.cos(angle), np.sin(angle)])
    v = xy @ u
    f = [v[i] - v[j] for i, j in chart.TREE]
    _, M, g, choices = settings(dict(row, flux=f), medium, rate)
    # For V=1/2 x.H.x, the coupling is 2 b V on each charge.
    x, y = xy.T
    output = {}
    for name, preparation in choices.items():
        baseline = analyze(M, g, *preparation)
        chart.require(
            abs(baseline["calibrated"]) + abs(baseline["transverse"]) < 1e-10,
            "Uniform field entered the reading",
        )
        columns = []
        for potential in (x * x - y * y, 2 * x * y):
            signal = np.r_[np.zeros(len(x)), rate * potential]
            a = analyze(M, signal, *preparation)
            columns.append([a["calibrated"], a["transverse"]])
        output[name] = np.array(columns).T
    return u, output


def average(row, medium=4, rate=1 / 18, count=120):
    # t is the transverse direction of the remote observer. The
    # trace-free part of the conditional Hessian is proportional to
    # -(u.t) (nt^T+tn^T), where n points outwards.
    theta = np.arange(12) * 2 * pi / 12
    n = np.column_stack((np.cos(theta), np.sin(theta)))
    t = np.column_stack((-np.sin(theta), np.cos(theta)))
    h = np.column_stack((-np.sin(2 * theta), np.cos(2 * theta)))
    records = [projections(row, medium, rate, 2 * pi * i / count) for i in range(count)]
    results = {}
    for name in records[0][1]:
        response = np.array([q[name] for _, q in records])
        coeff = np.array(
            [(n * (h @ q[name].T)).sum(axis=1) * (t @ u) for u, q in records]
        )
        # Independent projection. The radial part in a matched point-source
        # field uses gradient +u and Hessian I-2uu^T, in units of mu/r².
        point = []
        for u, q in records:
            x, y = u
            point.append(u @ q[name] @ [x * x - y * y, 2 * x * y])
        chart.require(abs(np.mean(point) / 2 - coeff.mean()) < 1e-10, "Angular trace")
        results[name] = dict(
            inward_factor=float(coeff.mean()),
            point_source_mu_factor=float(np.mean(point)),
            point_source_radial_range=[float(min(point)), float(max(point))],
            max_response_norm_sampled=float(
                np.linalg.norm(response, ord=2, axis=(1, 2)).max()
            ),
            axial_three_unit_radial=float(point[0] * 3 * sqrt(3) / (2 * pi)),
        )
    chart.require(
        abs(results["lower"]["inward_factor"] + results["upper"]["inward_factor"])
        < 1e-10,
        "Reversal",
    )
    for k in ("unread", "ground"):
        chart.require(abs(results[k]["inward_factor"]) < 1e-10, "Control")
    return results


def readings():
    row = chart.infinite()[-1]
    out = {}
    for name, medium, rate in (
        ("upper_stocks", 4, 1 / 18),
        ("vacancies", 0, 1 / 18),
        ("half_rate", 4, 1 / 36),
    ):
        first = average(row, medium, rate, 60)
        second = average(row, medium, rate, 120)
        for line in first:
            chart.require(
                abs(first[line]["inward_factor"] - second[line]["inward_factor"])
                < 1e-11,
                "Orientation quadrature",
            )
        out[name] = second
    return out
