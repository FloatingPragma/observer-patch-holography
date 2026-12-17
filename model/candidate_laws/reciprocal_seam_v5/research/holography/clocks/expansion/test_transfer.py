"""Use v5 exponentials in parallel layers, independent of the dyadic serial reader."""

import json
from decimal import Decimal, localcontext

import numpy as np
import pytest
from model.candidate_laws.reciprocal_seam_v5 import dynamics as v5
from model.candidate_laws.reciprocal_seam_v5.research.holography.clocks.expansion import (
    bounds,
    phase,
    pulses,
)
from scipy.linalg import expm


def saved(key):
    return json.loads((pulses.HERE / (key + ".json")).read_text())


def test_receipts_and_registration():
    data = pulses.compare(saved("contacts"))
    assert data == saved("pulses")
    assert bounds.derive(data) == saved("bounds")
    report = saved("contacts")
    report["records"][str(pulses.PATHS[0][0])]["slots"][str(pulses.PATHS[0][1])][1] = 3
    with pytest.raises(AssertionError):
        pulses.path(report, 0)


def apparatus(g, last):
    sites = pulses.PATHS[g]
    edges = saved("pulses")["edges"][g]
    links = [(sites[i], sites[i + 1]) for i in edges]
    law = v5.Sector(links, {s: 4 if s == sites[0] else 0 for s in sites}, [0] * 6)
    loc = [
        next(k for k, w in enumerate(law.words) if w[law.owners.index(s)] == 4)
        for s in sites
    ]
    op = np.eye(7, dtype=complex)
    cuts = {}
    for group in law.layers:
        op = expm(-1j * law._generator(group))[np.ix_(loc, loc)] @ op
        for name, i in pulses.STATIONS.items():
            if any(i == edges[k] or i == edges[k] + 1 for k in group) and (
                name != "C" or last or edges.index(3) in group
            ):
                cuts[name] = op
    return op, cuts


@pytest.mark.parametrize("g", [0, 1])
@pytest.mark.parametrize("last", [False, True])
def test_actual_layered_load_interventions(g, last):
    U, V = apparatus(g, last)
    p = saved("pulses")["panels"]["after_both" if last else "after_right"]

    def op(i, k):
        return V[i] @ np.linalg.matrix_power(U, k - 1)

    base = np.diag([0.5, 0.5, 0, 0, 0, 0, 0])
    for name, positions in p["profiles"][g].items():
        for n, reading in zip(pulses.PROFILE, positions, strict=True):
            flow = op(name, n)
            i = pulses.STATIONS[name]
            assert (
                abs((flow @ base @ flow.conj().T)[i, i] - reading / pulses.SCALE)
                < 2e-12
            )
    for row in p["trials"][g]:
        a, b = row["pair"]
        i, j = pulses.STATIONS[a], pulses.STATIONS[b]
        k = row["launch"]
        W = op(a, k)
        before = W @ base @ W.conj().T
        P = np.diag(np.eye(7)[i])
        Q = np.eye(7) - P
        after = P @ before @ P + Q @ before @ Q
        for t, (f, s) in enumerate(row["loads"]):
            transfer = op(b, k + t) @ W.conj().T
            free = (transfer @ before @ transfer.conj().T)[j, j].real
            seen = (transfer @ after @ transfer.conj().T)[j, j].real if t else free
            assert abs(free - f / pulses.SCALE) < 2e-12
            assert abs(seen - s / pulses.SCALE) < 2e-12
            if 0 < t < len(row["loads"]) - 1:
                assert abs(transfer[j, i]) < 1e-12


def test_phase_and_remote_standards():
    record = phase.compare(saved("contacts"))
    assert json.loads(json.dumps(record)) == saved("phase")
    assert record["own_hit"]["tested"] == 441
    assert record["own_hit"]["least_ratio"] > 513 / 512
    for item in record["from_L"]:
        assert item["C"]["delivered"] == item["R"]["delivered"]
        assert abs(item["C"]["delivered"][1] - record["L"]["diagonal"]) < 1e-9


@pytest.mark.parametrize("g", [0, 1])
def test_signed_occupations(g):
    U, V = apparatus(g, False)
    data = saved("phase")
    u = np.ones(7) / np.sqrt(7)
    for i, j in [("L", "L"), ("C", "C"), ("R", "R"), ("L", "C"), ("L", "R")]:
        q = np.eye(7)[pulses.STATIONS[i]] - u / np.sqrt(7)
        q /= np.linalg.norm(q)
        readings = data[i]["pilot"] if i == j else data["from_L"][g][j]["first_seven"]
        for n, r, s in readings:
            action = V[j] @ np.linalg.matrix_power(U, n) @ V[i].conj().T
            observed = [
                abs((action @ (u + c * q))[pulses.STATIONS[j]]) ** 2 / 2
                for c in [1, 1j, -1, -1j]
            ]
            expected = np.array(
                [float(phase.sy.Rational(x)) for x in (r, s)]
            ) / np.sqrt(6)
            np.testing.assert_allclose(
                [observed[0] - observed[2], observed[3] - observed[1]],
                expected,
                atol=1e-12,
                rtol=0,
            )


def test_sharp_brackets_and_shift_failure():
    b = saved("bounds")
    assert b["control"]["cycle_sums"] == [8, 7]
    assert b["right"]["cycle_sums"] == [8, 8]
    with localcontext() as context:
        context.prec = 50
        for origin, a, c in [("L", 5, 7), ("C", 2, 4)]:
            lo, hi = b["conditional"][origin]["h_limit_times_1e12"]

            def sign(n, a=a, c=c):
                x = (-Decimal(n) / 10**12).exp()
                return 1 - x**a - x**512 * (1 - x**c)

            assert sign(lo) < 0 < sign(hi)
    witness = saved("pulses")["panels"]["after_right"]
    witness["shifts"]["R"] = [1]
    with pytest.raises(AssertionError):
        bounds.compare(witness)
