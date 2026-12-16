"""Full-charge checks of the price shift, mirrored contacts and first broken match."""

import json
from itertools import combinations, product
from math import cos, sin

import numpy as np
import pytest
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from ...dynamics import Sector
from . import fragment_work as f


def test_receipt_and_two_line_bounds():
    trial, saved = f.report(), json.loads(f.OUT.read_bytes())
    for side, flags, hole, hit in (
        ("N", 0.00811, 0.004055, 0.000506),
        ("P", 0.00147, 0.0007368, 0.000092),
    ):
        for key, lower in (("flag", flags), ("flag_and_444_vacant", hole)):
            a, b, c, d = np.asarray(saved[side][key]) / f.UNIT
            centre = (a + b) / 2
            assert (
                centre - np.linalg.norm([a - centre, c - centre, d - centre]) - 4e-8
                > lower
            )
            np.testing.assert_allclose(
                trial[side].pop(key), saved[side].pop(key), atol=1e-8 * f.UNIT, rtol=0
            )
        assert 0.12497 * hole > hit
    assert json.loads(json.dumps(trial)) == saved


@pytest.mark.parametrize("side,total,work", [("N", 0, 36), ("P", 3, -72)])
def test_charge_and_phase(side, total, work):
    # Every successful layout of three ranks per input block, including all weak seats.
    choices = [list(combinations(range(n), 3)) for n in f.WIDTH]
    x = np.array([sum(p, ()) for p in product(*choices)])
    q = np.ones((27, 9), int)
    for row, weak in zip(q, product(range(3), repeat=3), strict=True):
        row[np.asarray(weak) + [0, 3, 6]] = [-3, 0, -3] if side == "N" else [0, -3, 0]

    def price(starts):
        field = np.zeros((len(x), len(q), 65), int)
        loc = x + np.repeat(starts, 3) - 370
        field[
            np.arange(len(x))[:, None, None],
            np.arange(len(q))[None, :, None],
            loc[:, None, :],
        ] = q
        return ((field.cumsum(axis=-1) - total) ** 2).sum(axis=-1), loc @ q.T

    a, b = price(f.NEAR), price(f.WIDE)
    assert np.all(b[1] == a[1]) and np.all(b[0] - a[0] == work)
    scores = json.loads(f.OUT.read_bytes())[side]
    assert scores["opening_rungs"] == work
    z = [complex(*scores["phase_XY"][j]) / f.UNIT for j in ("6", "7")]
    assert (
        abs(z[1] * z[0].conjugate() - complex(cos(work / 108), -sin(work / 108)))
        < 2e-12
    )


@pytest.mark.parametrize("weak,entry", [(5, 0), (4, -3)])
def test_first_broken_contact(weak, entry):
    # Native sector for either left group, every weak and hole position.
    # Identical positive colours realize the even exchange factor.
    _, slots = f.three_returns.chart()
    labels = [0] * 10
    labels[4:7] = [1, 1, weak]
    charges = [0, 1, 1, 1, 0, -3]
    edges = list(zip(range(9), range(1, 10), strict=True))
    block = Sector(
        edges,
        dict(enumerate(labels)),
        np.cumsum([charges[k] for k in labels[:-1]]) + entry,
    )
    words = np.asarray(block.words)
    launch = np.flatnonzero((words[:, 3:7] != 0).sum(axis=1) == 3)
    assert len(launch) == 12

    def replay(start):
        v = np.eye(len(words), dtype=complex)[:, launch]
        for j in range(9):
            layer = np.flatnonzero(slots[start - 3 : start + 6] == 1 + j % 7)
            v = expm_multiply(-1j * csr_matrix(block._generator(layer)), v)
            yield v

    near, wide = list(replay(392)), list(replay(374))
    for v, w in zip(near[:8], wide[:8], strict=True):
        np.testing.assert_allclose(v, w, atol=1e-12, rtol=0)
    rows = words[:, 9] != 0
    assert np.linalg.norm(near[8][rows]) < 1e-12
    # Operator bound, with all interference and arbitrary correlated spectators.
    hits = wide[8][rows]
    vacancy = np.diag((words[launch, 3] == 0).astype(float))
    assert np.linalg.eigvalsh(hits.conj().T @ hits - 0.12497 * vacancy).min() > -1e-12
    assert np.trace(hits.conj().T @ hits @ vacancy).real > 3 * 0.12497
