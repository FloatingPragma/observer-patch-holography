"""Check signed prices and phases by direct fields in contact coordinates."""

from fractions import Fraction as F
from itertools import product
import json

import numpy as np
import pytest
from model.candidate_laws.reciprocal_seam.openwave.row_14.ordinary_mass import (
    study as s,
)


def test_replay():
    receipt = json.loads((s.HERE / "result.json").read_text())
    assert s.run() == receipt
    for r in [receipt["source"], receipt["control"]]:
        balance = {k: F(v) for k, v in r["material"]["odd"].items()}
        assert balance["LU"] - balance["LL"] == balance["UL"] - balance["UU"] == F(1, 2)
        assert r["mean"]["mixed"] < 0
    assert 0 < receipt["source"]["mean"]["full"] < 0.05
    assert receipt["control"]["mean"]["full"] < 0
    with pytest.raises(ValueError):
        s.decode([0, 0, 0])


@pytest.mark.parametrize("case", ["source", "control"])
def test_independent(case):
    receipt = json.loads((s.HERE / "result.json").read_text())
    r = receipt[case]
    t, c, area, div, _, _ = s.tags.loc.src.chart(1)
    D = div.toarray()
    C = c.toarray()
    q = np.zeros(80)
    core = sum(r["groups"], [])
    q[core] = 1
    q[[51, 48]] = -3
    q[50] = 0
    e = np.linalg.lstsq(D, q, rcond=None)[0]
    assert np.max(abs(D @ e - q)) < 1e-12
    mask = np.array([a in core and b in core for a, b in t.seams])
    cost = {}
    for k in s.KEYS:
        J = np.zeros_like(e)
        for letter, (a, b) in zip(k, receipt["openings"], strict=True):
            if letter == "U":
                J[t.seams.index((b, a))] = -3
        stat = np.linalg.lstsq(D, q + D @ J, rcond=None)[0]
        cost[k] = stat**2 / 18
        assert abs(cost[k].sum() - r["branches"][k]["stationary"]) < 1.0e-10
        if k == "LL":
            continue
        signs = np.array(r["echo"]["signs"]).T
        z = {
            "LU": 2 * (signs[0] + 1j * signs[1]),
            "UL": 2 * (signs[2] + 1j * signs[3]),
            "UU": signs[4] - signs[5] + 1j * (signs[6] + signs[7]),
        }[k]
        # Strict inverse phase in real space, without a frequency decomposition.
        phase = 0.0
        a = np.zeros_like(e)
        phi = np.zeros_like(area)
        for n in range(1, 4801):
            phase -= J @ (J + 2 * e + a) / 108
            phi -= C.T @ (a + J) / 3
            a += C @ (phi / area) / 3
            if n in receipt["waits"]:
                w = z[receipt["waits"].index(n)]
                assert abs(np.exp(1j * phase) - w / abs(w)) < 1e-8
        for errors in product([-0.01, 0.01], repeat=3):
            v = s.decode(z[1:] * np.exp(1j * np.array(errors)))[-1]
            assert abs(v - (cost[k] - cost["LL"]).sum()) < 0.000175
    for u, v in product(("LL", "UL"), ("LU", "UU")):
        diff = cost[u] - cost[v]
        take = mask | (diff < 0)
        assert abs(diff[take].sum() - r["comparisons"][u + "-" + v]["least"]) < 1e-10
    mean = (cost["LL"] + cost["UL"] - cost["LU"] - cost["UU"]) / 2
    assert abs(mean[mask | (mean < 0)].sum() - r["mean"]["least"]) < 1e-10
