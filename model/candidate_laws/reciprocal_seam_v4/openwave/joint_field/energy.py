"""Can the inherited field invariant pay for a moving charge and its exchange?"""

import json
from math import comb
from pathlib import Path

import numpy as np
from scipy.special import roots_hermitenorm

from ...source import check_chart
from ...research.free_records.box import cli
from . import area, flight
from .vacuum import bank, compress, modes, H, J, CHI, G


def field_price(records, lam):
    # Only equal-count electric data. First three diagonal excesses suffice.
    s, t, u = np.array(records["electric_lower_triangles"][:3])[
        :, np.cumsum(np.arange(1, 27)) - 1
    ]
    return float(CHI * np.sum((s + (2 - (2 - lam) ** 2) * t + u) / (2 * lam)))


def readout(v):
    # Two measurements on separate copies. Orthogonal parity sectors.
    p = (abs(v) ** 2).sum(axis=0)
    signs = []
    for i in (1, 2):
        overlap = 2 * (v[:, 0].conj() * v[:, i]).sum(axis=0).real
        signs.append(overlap + p[3 - i] * np.array([[1], [-1]]))
    signs = np.array(signs)
    return dict(
        strict=(p[:, :, 1].mean(axis=1), signs[:, :, 1].mean(axis=1)),
        erased=(p[:, 0, 1], signs[:, 0, 1]),
    )


def study(cap):
    chart, sites, c, _, k, _, _, _, base = modes()
    lam = H**2 * k
    # Electrostatic squared lengths follow separately from endpoint charge.
    d = np.zeros((len(chart.seams), max(max(edge) for edge in chart.seams) + 1))
    for j, (u, v) in enumerate(chart.seams):
        d[j, u], d[j, v] = 1, -1
    proj = d @ np.linalg.pinv(d)
    np.testing.assert_allclose(proj @ c, 0, atol=1e-12, rtol=0)
    np.testing.assert_allclose(proj @ proj, proj, atol=1e-12, rtol=0)
    assert round(np.trace(proj)) == 79
    field = np.tile(base, (3, 1))
    field[1, sites[0]] += J
    field[2, sites[1]] += J
    static = np.sum((field @ proj) ** 2, axis=1)
    static = CHI * (static - static[0])
    wave, mean = bank(4)
    f, _ = compress(wave, "joint")
    v = flight.launch(comb(8 + cap, cap))
    initial = readout(v)
    seen = initial
    data = dict(strict=[], erased=[])
    for j in range(4):
        v, _, _ = flight.step(v, j, mean[j], f[j], cap)
        end = readout(v)
        rec = area.compare(cap, j + 1)
        held = field_price(rec["parked"], lam) + static[1] / 2
        np.testing.assert_allclose(held, CHI * J**2 / 2, atol=1e-12, rtol=0)
        if j == 0:
            mixed = field_price(rec["mixed"], lam) - field_price(rec["parked"], lam)
        if cap == flight.CAP and j == 3:
            saved = json.loads(Path(area.__file__).with_suffix(".json").read_bytes())
            assert (
                abs(
                    field_price(saved["readings"]["strict"], lam)
                    - field_price(rec["strict"], lam)
                )
                < 1e-12
            )
        for name, items in data.items():
            p, signs = end[name]
            transverse = field_price(rec[name], lam)
            longitudinal = float(static @ p)
            total = longitudinal + transverse
            old = items[-1]["field"] if items else CHI * J**2 / 2
            active = j % 2
            before = seen[name][1]
            exchange = G * (before[active] - signs[active])
            switch = G * (before[1 - active] - before[active]) if j else 0.0
            items.append(
                dict(
                    count=j + 1,
                    lower=p.tolist(),
                    signs=signs.tolist(),
                    field=total,
                    static=longitudinal,
                    transverse=transverse,
                    change=total - old,
                    exchange_change=float(exchange),
                    switch=float(switch),
                    residual=float(total - old + exchange),
                )
            )
        seen = end
    return dict(
        mixed=mixed,
        static=static.tolist(),
        initial={k: z.tolist() for k, (_, z) in initial.items()},
        arms=data,
    )


def heating():
    _, sites, c, a, _, _, _, _, _ = modes()
    k = H**2 * (c / a) @ c.T
    wave, mu = bank(1)
    var = float(np.linalg.norm(wave[0, 0]) ** 2)
    assert mu[0, 0] == 0 and var < 32
    rate = float(k[sites[0], sites[0]])
    assert rate > 0

    def price(degree):
        x, w = roots_hermitenorm(degree)
        d = CHI * J * (np.sqrt(var) * x + J / 2)
        angle = np.sqrt(G * G + d * d)
        sinc = np.sin(angle) / angle
        term = 0.25 * (G / angle) ** 2 * sinc * (sinc - np.cos(angle))
        return float(CHI * J * J * rate * np.average(term, weights=w))

    result = price(48)
    assert abs(price(24) - result) < 1e-13 and result > CHI * J * J * rate / 40
    return dict(
        diagonal=rate, variance=var, change=result, floor=CHI * J * J * rate / 40
    )


def read(mounted=False):
    source = check_chart(mounted)
    result = study(flight.CAP)
    mixed = heating()
    assert abs(result["mixed"] - mixed["change"]) < 1e-11
    coarse = study(6)
    for key, rows in result["arms"].items():
        for row, other in zip(rows, coarse["arms"][key], strict=True):
            assert abs(row["residual"] - other["residual"]) < 1e-8
    return dict(
        heating=mixed,
        manifest=source["manifest_sha256"],
        start=CHI * J**2 / 2,
        caps=[6, flight.CAP],
        **result,
    )


if __name__ == "__main__":
    cli(read, __file__)
