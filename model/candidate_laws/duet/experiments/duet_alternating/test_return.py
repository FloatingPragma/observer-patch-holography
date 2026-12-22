"""Check the first-hit flux independently and audit the separate clock register."""

from copy import deepcopy
import gzip
import json

import numpy as np
import pytest

from model.candidate_laws.duet.experiments.duet_paid import read as saved
from . import potential, returns


def test_shell_law_and_budget():
    adj, lap, g, bank = potential.operator()
    assert bank == 17
    # Propagate each unabsorbed mass one step. Do not solve a linear system.
    current = np.eye(20)[bank].copy()
    total = np.zeros(20)
    for _ in range(3000):
        total += current
        current = current[adj].mean(axis=1)
        current[5] = 0
    np.testing.assert_allclose(total, g[bank], atol=2e-12, rtol=0)
    assert abs(total.sum() - 35) < 1e-10
    distance = potential.shell(adj, bank)
    for k in range(5):
        cut = distance <= k
        assert abs(cut @ lap @ total - 1) < 1e-12
        if k:
            assert abs(cut @ lap[:, bank]) < 1e-12
    bounds = potential.exposure(100, g, bank)
    assert np.all(bounds[:, 0] <= 100 * total) and np.all(100 * total <= bounds[:, 1])


def test_fresh_branches_and_forged_contact():
    adj, lap, g, bank = potential.operator()
    record = returns.panel(20, 0, 3)
    actual, count, waits = potential.audit([record], bank, adj)
    assert actual[5] == 0 and count == actual.sum() + 15 and waits > 0
    bad = deepcopy(record)
    bad[-1][0][0][0][0] = bank
    with pytest.raises(AssertionError):
        potential.audit([bad], bank, adj)
    bad = deepcopy(record)
    bad[-1][0][0][0][1][-1] = 0
    with pytest.raises(AssertionError):
        potential.audit([bad], bank, adj)


def test_return_counts_and_contact_calibration():
    _, rows = json.loads(
        gzip.decompress((returns.BASE / "returns.json.gz").read_bytes())
    )
    # Independently reconstruct every calibrated edge from the new payments.
    # Use only the random outward legs, never the prescribed shortest refunds.
    observed = [set() for _ in range(20)]
    for bank, _, _, trips in rows:
        for outward, _ in trips:
            i = bank
            for j, _ in outward:
                observed[i].add(j)
                observed[j].add(i)
                i = j
    assert [sorted(s) for s in observed] == potential.operator()[0].tolist()
    assert rows[2] == returns.panel(2, 0, len(rows[2][-1]))
    report = potential.report()
    saved.compare(
        json.loads(json.dumps(report)),
        json.loads((returns.BASE / "potential.json").read_bytes()),
    )
    for r in report["cases"]:
        assert r["visits"][5] == 0
        assert r["steps"] == sum(r["visits"])
        assert r["payments"] == r["steps"] + 5 * r["launches"]
        assert r["walk_coverage"] == r["clock_coverage"] == 20
        assert r["remote"] == 15
        assert all(lo < r["launches"] < hi for _, lo, hi in r["flux"])
