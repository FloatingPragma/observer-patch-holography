"""Replay the finite checks and break the property behind each of them."""

import json
import os
import random
from pathlib import Path

import numpy as np
import pytest

from . import dynamics, spheres
from . import foundations as f
from .runner import rounded


def test_saved_results():
    saved = json.loads((f.HERE / "foundations.json").read_bytes())
    assert json.loads(json.dumps(rounded(f.run()))) == saved
    cut = saved["currents"]
    assert cut["directions"] == 12
    assert cut["silent_chi2"] < cut["silent_programs"] + 5 * (2 * cut["silent_programs"]) ** 0.5


def test_agreement_needs_a_link_and_one_priority():
    peers = [[1], [0, 2], [1], []]
    held = f.table(peers, [0, 1, 2, 1])
    assert [{o: e[0] for o, e in row.items()} for row in held] == [{0: 0, 1: 1, 2: 2}] * 3 + [{3: 1}]
    assert held[0][2] == (2, 2, 1)
    # Reversing the priority of two contacts at one home changes what both ends write.
    runs = [
        f.settle([0, 4, 6], c, 7, random.Random(0))
        for c in ([(0, 1), (1, 2)], [(1, 2), (0, 1)])
    ]
    assert runs[0][0] != runs[1][0]


def test_support_fails_when_one_home_reverses_its_gateways(monkeypatch):
    board = spheres.preparation(1)
    g, back = board["neighbors"].copy(), board["reverse"].copy()
    flip = np.array([0, 2, 1])
    g[7], back[7] = g[7, flip], back[7, flip]
    for s, j in enumerate(g[7]):
        back[j, back[7, s]] = s
    monkeypatch.setattr(f.spheres, "preparation", lambda level: {"neighbors": g, "reverse": back})
    with pytest.raises(AssertionError):
        f.support(1)


def test_routes_without_a_loop_turn_nothing(monkeypatch):
    read = f.accepted

    def family(board):
        # The gateways between a central home and its three siblings form a tree.
        home = np.arange(len(board["neighbors"]))[:, None] // 4
        return read(board) & (board["neighbors"] // 4 == home)

    monkeypatch.setattr(f, "accepted", family)
    result = f.loops(1)
    assert (result["loops"], result["rotations"], result["lifts"]) == (0, 1, 1)


def test_a_dropped_outcome_is_seen(monkeypatch):
    write = dynamics.write
    monkeypatch.setattr(f.dynamics, "write", lambda a, b, e=0: write(a, b, e)[:1])
    with pytest.raises(AssertionError):
        f.least_informed()
    with pytest.raises(ValueError, match="incomplete"):
        f.events()


def test_the_pair_trials_supply_the_two_charged_directions():
    cut = json.loads(f.CLICKS.read_bytes())["level202-r13952"]
    assert f.currents(cut, pairs=False)["directions"] == 10


@pytest.mark.skipif("OPH_V5_OBSERVATIONS" not in os.environ, reason="needs the mounted archive")
def test_archived_clicks():
    root = Path(os.environ["OPH_V5_OBSERVATIONS"])
    assert f.tally(root / "level10") == json.loads(f.CLICKS.read_bytes())["level10"]
