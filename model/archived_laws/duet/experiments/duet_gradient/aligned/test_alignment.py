from copy import deepcopy

import numpy as np
import pytest

from . import read, run
from .law import paths
from ..run import layout


def test_exact_denominator_and_all_stalled_patterns():
    mesh, d, c = layout()
    # Verify both defining equations after rounding. No floating eigenvalue
    # or matrix inversion serves as the integrality certificate.
    z = np.rint(60 * np.linalg.pinv(d) @ d).astype(int)
    np.testing.assert_array_equal(d @ z, 60 * d)
    assert not (c.T @ z).any() and np.any(abs(z) == 1)

    def connected(adjacency):
        reached = {0}
        for _ in range(len(adjacency)):
            reached.update(np.flatnonzero(adjacency[list(reached)].any(axis=0)))
        return len(reached) == len(adjacency)

    assert connected(d @ d.T < 0)
    assert np.lcm(60, 25) == run.Aligned.parts
    assert len(mesh.pair) == 30 and c.shape == (30, 12)
    adjacency = (abs(c.T @ c) == 1).astype(int)
    signs = np.eye(12, dtype=int)[0]
    for _ in range(12):
        signs = np.sign(6 * signs - c.T @ (c @ signs))
    oriented = c * signs
    assert np.all(np.count_nonzero(oriented, axis=1) == 2)
    assert not oriented.sum(axis=1).any()
    np.testing.assert_array_equal(
        oriented.T @ oriented, 5 * np.eye(12, dtype=int) - adjacency
    )
    assert connected(adjacency)
    sets = (np.arange(1, 4095)[:, None] >> np.arange(12)) & 1
    cores = sets[np.all((sets == 0) | (sets @ adjacency >= 3), axis=1)]
    assert min(cores.sum(axis=1)) == 6
    caps = cores[cores.sum(axis=1) == 6]
    assert len(caps) == 12
    assert len(paths()) == 60
    with pytest.raises(ValueError, match="complete face sweep"):
        run.Aligned(np.ones(20, int)).clear(None, run.ORDER[:-1])
    for v in caps:
        assert sorted((adjacency @ v)[v == 1]) == [3, 3, 3, 3, 3, 5]
        state = oriented @ v
        assert np.max(abs(c.T @ state)) == 2
        # The single-face plateau breaks under a connected three-face move.
        assert any(abs(b @ state) == 6 for _, b in paths())
        sim = run.Aligned(np.ones(20, int))
        sim.hands[:] = np.eye(5)[4]
        sim.reserve2.fill(6)
        sim.energy2 = sim.total()
        sim.work[:] = state
        rng = np.random.default_rng(42)

        def approve(i):
            while (
                sim.compare(run.duet.Opportunity("face", i, 0), rng)[0]["outcome"]
                == "waiting"
            ):
                pass

        changes = sim.clear(approve, run.ORDER)
        assert len(changes) == 1
        assert not sim.posted.any() and not sim.work.any()


def test_amounts_from_quiet_endpoints():
    records = read.records()
    assert [r["arm"] for r in records] == list(range(4))
    assert 4 * (50 + 10) <= 300
    for row in records:
        books = row["books"]
        views = [dict(pairs=b["pairs"], faces=b["faces"]) for b in books]
        amount, misses, _ = read.audit(views)
        assert amount == 12 and misses[0] == 0
        assert len(read.pairs(views)[0]) == 50
        first = np.array([b["posted"][0] for b in books])
        np.testing.assert_allclose(
            first, 12 * 300 * read.response(), atol=1e-10, rtol=0
        )
        assert all(b["posted"][1] == 0 for b in books)
        assert all(len(c) <= 1 for c in row["changes"])
    assert records[0]["changes"][0] and records[1]["changes"][0]
    damaged = deepcopy(views)
    damaged[5]["pairs"]["8"] = "00"
    with pytest.raises(ValueError):
        read.audit(damaged)
