"""Calibrate against direct v5 propagation without reusing the reduced gate table."""

import json
from fractions import Fraction as F

import numpy as np

from . import radar as r


def sector(info, field):
    guide, centre = info[:2]
    sites = guide["sites"]
    keys = guide["trees"][0]
    edges = [tuple(map(sites.index, guide["order"][k][1:])) for k in keys]
    word = [5] * 15
    word[sites.index(centre)] = 1
    flux = [field[k] for k in keys]
    [((w, e, _), amplitude)] = r.s.law.primary(word, edges, flux).items()
    assert list(w) == word and list(e) == flux and amplitude == 1
    sec = r.s.law.Sector(edges, dict(enumerate(w)), e)
    order = np.argsort([u.index(1) for u in sec.words])
    return [
        r.s.expm(-1j * sec._generator(layer))[np.ix_(order, order)]
        for layer in sec.layers
    ]


def native(info, f, rim):
    gates = sector(info, f)
    b = info[0]["sites"].index(rim)
    c = info[0]["sites"].index(r.CENTRE)
    v = np.eye(15)[:, c]
    for g in gates:
        v = g @ v
    p = abs(v[b]) ** 2
    v = gates[0][:, b]
    each = []
    for _ in range(6):
        pure = np.outer(v, v.conj())
        mark = pure.copy()
        mark[c, :] = 0
        mark[:, c] = 0
        mark[c, c] = pure[c, c]
        for g in gates[1:]:
            mark = g @ mark @ g.conj().T
            pure = g @ pure @ g.conj().T
            assert abs(mark[b, b] - pure[b, b]) < 1e-12
        mark = gates[0] @ mark @ gates[0].conj().T
        pure = gates[0] @ pure @ gates[0].conj().T
        v = np.linalg.multi_dot([gates[0], *reversed(gates[1:]), v])
        a = pure[b, b].real
        m = mark[b, b].real
        each.append([a, m, m - a])
    return p, np.array(each)


def test_chart_and_contacts():
    report = r.compare()
    assert json.loads(json.dumps(report)) == json.loads(
        (r.HERE / "result.json").read_text()
    )
    tree, fields, _, _ = r.inputs()
    for r0, info in zip(r.ROOTS, tree, strict=True):
        forecast = report["arms"][str(r0)]
        assert forecast["tests"] == 3 * 432
        for k in r.CELL:
            raw, checks = native(info, fields[k], r0)
            a, b = forecast["registered"][str(k)]
            assert abs(raw - a / r.SCALE) < 2e-12
            assert np.max(abs(checks[:3] - np.array(b) / r.SCALE)) < 2e-12
            if r0 == 1118:
                weights = np.array(report["later_control"]["forecast"]) / r.SCALE
                assert abs(weights @ np.r_[1, checks[2:5, 2]] - checks[5, 2]) < 3e-12


def test_entropy_ambiguity_and_clock_limit():
    report = json.loads((r.HERE / "result.json").read_text())
    assert report["geometry"]["inside"] == [[790, 1113], [790, 1113, 1118]]
    assert report["arms"]["1118"]["archive_gap_floor"] > 126_000_000
    N = report["geometry"]["common_intervals"]
    for sign in (-1, 1):
        q = 1 + F(sign, N + 1)
        offset = -N * (q - 1) / 2
        L = F(1, 2)
        for n in range(N + 1):
            a = offset + q * n
            assert abs(a - n) < L and a + L <= n + 1
            if n:
                assert n - 1 + L <= a
        assert abs(q - 1) < F(1, N)
