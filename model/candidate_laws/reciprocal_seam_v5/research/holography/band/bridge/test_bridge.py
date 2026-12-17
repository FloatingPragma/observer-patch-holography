"""Calibration, sharp-reading invariance and the two-blade bridge certificate."""

import json
import os
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam_v5.base.cell import probe_blades
from model.candidate_laws.reciprocal_seam_v5.base.release import RATE, Sector
from model.candidate_laws.reciprocal_seam_v5.research.holography.band.bridge import (
    passage,
)
from model.candidate_laws.reciprocal_seam_v5.research.holography.band.orientation import (
    calibration,
)


def saved(name):
    return json.loads((passage.HERE / name).read_bytes())


def test_two_grants_one_crossing():
    four, eight = saved("archive.json")["levels"]
    assert (four["last_both"], eight["last_both"]) == (5, 1062)
    assert eight["nonzero"] == 123 and eight["visible_colour"] == 92
    named = four["named"]
    a, b, c, d = named["terminal_charge"]
    assert [b - a, c - d] == named["predicted"] == named["observed"] == [-1, 4]
    assert named["if_stay"] == [0, 3] and named["returns"] == [0, 0]
    assert named["appointments"] == [31, 255, 255, 31]
    assert named["links"][1] == saved("turns.json")["prepared_gateway"]


def test_sharp_tree_gauge():
    """A sign at the middle crossing changes amplitudes and preserves sharp histories."""
    named = saved("archive.json")["levels"][0]["named"]
    homes = [5011, 5008, 5088, 5091]
    # Local order follows the actual ballots. The middle edge is oriented 5088 to 5008.
    edges = [(5091, 5088), (5011, 5008), (5088, 5008)]
    labels = dict(zip(homes, named["sharp_terminal"], strict=True))
    sector = Sector(edges, labels, [0, 0, 1])
    assert sector.layers == ((0, 1), (2,))
    R = np.array([1, 1, -1, -1, 1, 1])
    r, s = map(sector.owners.index, (5088, 5091))
    u = sector.owners.index(5008)
    signs = np.array([R[w[r]] * R[w[s]] for w in sector.words])
    i = np.arange(len(sector.words))
    psi = sector.launch()
    difference = 0
    for n in range(1, 8):
        active = sector.layers[(n - 1) % 2]
        h = sector._generator(active)
        # Dress only the exchange across the bridge. Keep its identity term.
        g = h.copy()
        if 2 in active:
            twist = np.array([R[w[r]] * R[w[u]] for w in sector.words])
            g[i, sector.swaps[2]] += RATE * (1 - twist)
        assert np.array_equal(g, signs[:, None] * h * signs)
        psi = expm(-1j * g) @ psi
        expected = sector.evolve(n)
        difference = max(difference, float(max(abs(psi - expected))))
        assert np.max(abs(abs(psi) ** 2 - abs(expected) ** 2)) < 1e-13
        assert np.max(abs(psi - signs * expected * signs[0])) < 1e-13
    assert difference > 0.1


def test_every_single_blade_has_a_stabilizer():
    cert = saved("turns.json")
    table, words, _ = calibration()
    group = {tuple(p) for p in words[::2]}
    signs = {
        int(i): np.diag(d + [1, 1]) for i, d in cert["diagonal"].items() if i != "0"
    }
    assert len(group) == 60 and len(signs) == 3
    # Right multiplication acts freely on the candidate rotations.
    for i in signs:
        for g in words[::2]:
            alt = g[words[i]]
            assert tuple(alt) in group and not np.array_equal(g, alt)
    for _, b in probe_blades():
        B = np.array(b, complex)
        assert any(np.array_equal(D @ B @ D, B) for D in signs.values())
    assert np.max(abs(table[30, 110, [4, 12], 0] / 2 - cert["identity"])) < 1e-11
    assert abs(table[30, 110, 6, 1] / 2 - cert["check"]["identity"]) < 1e-11


def test_readout_and_copy_control():
    cert = saved("turns.json")
    all_trials = np.array(
        [e["joint_plus"] + [e["check"]] for e in cert["alternatives"].values()]
    )
    d = np.max(abs(all_trials[:, None, :2] - all_trials[None, :, :2]), axis=2)
    assert np.min(d[np.triu_indices(len(d), 1)]) > 0.00178
    assert (
        np.min(np.max(abs(all_trials - cert["check"]["copied_identity"]), axis=1))
        > 0.00183
    )
    assert 6 * np.exp(-2 * (2**23) * 0.0008**2) < 0.00014


def test_certificate():
    pytest.importorskip("flint")
    from model.candidate_laws.reciprocal_seam_v5.research.holography.band.bridge import (
        turn,
    )

    assert (
        json.dumps(turn.calculate(), indent=2) + "\n"
        == (passage.HERE / "turns.json").read_text()
    )


@pytest.mark.skipif(
    "OPH_V5_OBSERVATIONS" not in os.environ, reason="needs mounted v5 observations"
)
def test_archive():
    for record in saved("archive.json")["levels"]:
        assert (
            passage.census(Path(os.environ["OPH_V5_OBSERVATIONS"]), record["level"])
            == record
        )
