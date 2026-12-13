"""Independent diagonalization, all repair outcomes and missing-ring control."""

from fractions import Fraction
from itertools import product
import json

import numpy as np
import pytest
from scipy.sparse import csr_matrix
from . import read as a


@pytest.fixture(scope="module")
def inputs():
    return a.r.chart(), json.loads((a.HERE / "readings.json").read_text())


def test_receipt(inputs):
    _, record = inputs
    assert json.loads(json.dumps(a.run())) == record


def restricted_velocity(links):
    # Independent finite compression of the dual operator. This is only a
    # cross-check. The certificate uses no artificial rim condition.
    blocks = [json.loads(p.read_bytes()) for p in (a.HALO.PARENT, a.HALO.HALO)]
    blocks.extend(json.loads(a.EXTRA.read_bytes()))
    groups = [g for block in blocks for g in block["faces"]]
    missing = {tuple(e) for block in blocks for e in block["missing"]}
    rows = {}
    for i, g in enumerate(groups):
        for loop in g:
            for x, y in zip(loop, loop[1:] + loop[:1]):
                edge = tuple(sorted((x, y)))
                if edge not in missing:
                    rows.setdefault(edge, np.zeros(len(groups)))[i] += (
                        1 if x < y else -1
                    ) / np.sqrt(len(g))
    B = csr_matrix(np.stack(list(rows.values())))
    vals, U = np.linalg.eigh((B.T @ B).toarray())
    assert vals.min() > 0 and vals.max() < 9
    angles = np.arccos(1 - vals / 18)
    correction = (angles / np.sin(angles) - 1) / vals
    Q = np.stack([rows[e] for e in links]) @ U
    return np.eye(len(links)) + (Q * correction) @ Q.T


def test_all_bills(inputs):
    (links, D, C, _), record = inputs
    F = restricted_velocity(links)
    ballots = {int(k): v for k, v in json.loads(a.r.ballots.FILE.read_bytes()).items()}
    for case in record["cases"]:
        counts = np.array([float(Fraction(q)) for q in case["mean_turns"]])
        drive = np.array(C[:, record["faces"]], float) @ counts
        for arm in record["arms"]:
            payments = []
            for rev in [True, False]:
                for active in ["X", "Y"] if case["name"] == "separate" else ["both"]:
                    stock, e = a.r.setup(links, D, arm["high"], rev, arm["block"])
                    if active != "both":
                        path = a.r.X if active == "Y" else a.r.Y
                        for i in path[1::2]:
                            stock[i] = 5
                    writes = a.r.service(ballots, stock)
                    x = np.array(e, float).ravel() + drive
                    costs = []
                    for flags in product([0, 3], repeat=len(writes)):
                        dx = np.zeros_like(x)
                        for (i, j), v in zip(writes, flags, strict=True):
                            dx[links.index(tuple(sorted((i, j))))] = v if i < j else -v
                        costs.append(
                            (dx @ (F @ (2 * x + dx)) / 36, dx @ (2 * x + dx) / 36)
                        )
                    payments.append(np.mean(costs, axis=0))
            energy, quadratic = np.mean(payments, axis=0)
            assert abs(quadratic) < 1e-14
            assert abs(energy - case["increments"][arm["mask"]]) < float(
                record["increment_error"]
            )


def test_one_ring_too_few(inputs):
    chart, _ = inputs
    blocks = [json.loads(p.read_bytes()) for p in (a.HALO.PARENT, a.HALO.HALO)]
    blocks.extend(json.loads(a.EXTRA.read_bytes())[:-1])
    with pytest.raises(AssertionError):
        a.Atlas(blocks).gram(chart[0], a.inputs(chart)[0])


def test_unbalanced_turn(inputs):
    chart, _ = inputs
    gram = a.geometry()[0].gram(chart[0], a.inputs(chart)[0])[1]
    for split in (True, False):
        counts = a.design(gram, split)
        for k in range(3):
            wrong = counts.copy()
            wrong[k] += 1
            assert max(map(abs, a.expected(gram, wrong, split))) > 1e-4
