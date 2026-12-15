"""Compare the Gaussian integers to the one-marker and collision sectors."""

import json
import numpy as np
import pytest

from . import flight_edges as q, free_pilot as p

DATA = json.loads(q.OUT.read_bytes())


def test_exact_threshold_and_control():
    assert q.record(DATA["holders"], DATA["priority"]) == DATA
    assert DATA["rows"][-1]["span"] == [1, 15]
    # The next layer opens both ends of the support.
    assert {0, 15} <= set(DATA["visits"][0])
    for sign, row in zip((1, -1, 1, -1), DATA["rows"], strict=True):
        x, y, h, n = (row[k] for k in ("X", "Y", "H", "denominator"))
        # Exact B-32C = (X-Y+sqrt(2)*H)/(16*n), sign survives .0002
        # absolute error on B and C independently.
        assert (
            sign * (x - y) * 10000 + min(sign * h * 14142, sign * h * 14143)
            > 16 * n * 66
        )
        assert row["determinant"] > 7e-5
        assert row["left_tail"] >= 0.125 and row["right_tail"] > 0.26
        # Independently randomize the relative launch phase. The signs
        # remain even though all cross terms proportional to H are lost.
        assert sign * (x - y) > 0


def test_native_colour_and_alternating_words():
    left, right = json.loads(q.PAIR.read_bytes())["arms"]
    pilot = p.pair(right, p.RANKS[1], 4, (5,))[0, 1] @ np.ones(2) / np.sqrt(2)
    ref = np.outer(pilot, pilot.conj())
    effect = p.collision(left[:4], p.RANKS[0][:3], 3)
    sites = DATA["holders"]
    blocks = []
    for start in [7, 8]:
        block = p.sector(
            sites, DATA["priority"], [1 + int(i == start) for i in range(17)]
        )
        idx = [
            next(
                i for i, w in enumerate(block.words) if w[block.owners.index(site)] == 2
            )
            for site in sites
        ]
        assert len(block.layers) == 5
        blocks.append((block, idx))
    for row in DATA["rows"]:
        x, y = [b.evolve(row["stop"])[i] for b, i in blocks]
        xy = np.column_stack([x / np.sqrt(2) - 1j * y / 2, -1j * y / 2])
        mass = (abs(xy) ** 2).sum(axis=1)
        assert np.linalg.norm(mass[[0, -1]]) < 1e-20
        assert mass[:6].sum() == pytest.approx(row["left_tail"], abs=1e-9)
        assert mass[9:].sum() == pytest.approx(row["right_tail"], abs=1e-9)
        assert mass @ (np.arange(17) - 7) == pytest.approx(
            row["centroid_offset"], abs=1e-9
        )
        pool = xy[[6, 8]]
        k = pool.T @ pool.conj() / 2
        assert np.linalg.det(k).real == pytest.approx(row["determinant"], abs=1e-12)
        rates = p.counts(effect, [k], ref)[0]
        np.testing.assert_allclose(
            rates, [row["two_marks"], row["alternating"]], atol=1e-12, rtol=0
        )
        assert p.contrast(rates) == pytest.approx(row["contrast"], abs=1e-9)
        # One tap drawn uniformly over the entire flight path.
        all_sites = xy.T @ xy.conj() / len(xy)
        assert np.linalg.det(all_sites).real > 0
        assert abs(p.contrast(p.counts(effect, [all_sites], ref))[0] - 0.5) < 1e-12
