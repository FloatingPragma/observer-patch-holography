"""Check the two instruments against separate direct whole-sector exponentials."""

import json

import numpy as np
from scipy.linalg import expm

from .. import charge, replay
from . import branches, guides, persistence, trees


def test_extrema():
    data = persistence.report()
    assert data == json.loads((replay.HERE / "dimer/persistence.json").read_bytes())
    for name in branches.SOURCES:
        a, b = data["line"][name], data["sides"][name]
        assert a["free"] > .58 and b["free"] < .33
        for row in (a, b):
            assert abs(min(row["by_count"])-row["free"]) <= 2e-6
            assert row["same_input"] < row["monitored"] < row["free"]
    terminal = data["line"]["deposited"]["terminal_only"]
    assert terminal[-1] > .807 and terminal.index(min(terminal)) == 32
    assert min(terminal) < .264


def test_whole_sector():
    tree = next(trees.trees())
    for h in (tree.line(), tree):
        n = len(h.homes)
        x, y = guides.placements(n)
        ss = charge.release.Sector(
            [h.edges[i] for i in h.contacts],
            {i: (5 if i == 0 else 0 if i == 1 else 4) for i in range(n)},
            [h.reference[i] for i in h.contacts])
        pos = np.searchsorted(x*n+y, [v.index(5)*n+v.index(0) for v in ss.words])
        stops = branches.questions(h)
        gates = [expm(-1j*ss._generator(group)) for group in ss.layers]
        effects, meter = persistence.columns(h, "deposited")
        v = np.eye(n*(n-1), dtype=complex)[pos][:, persistence.launch_indices(h)]
        watched = v.copy()
        for t, effect in enumerate(effects):
            keep = stops["together" if t == len(effects)-1 else "close"][pos]
            assert np.linalg.norm(v[keep].conj().T @ v[keep]-effect) < 1e-10
            watched[~keep] = 0
            if t < len(effects)-1:
                g = gates[t % len(gates)]
                watched = g @ watched
                v = g @ v
        assert np.linalg.norm(watched.conj().T @ watched-meter) < 1e-10
