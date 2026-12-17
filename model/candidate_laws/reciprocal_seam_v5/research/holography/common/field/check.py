"""Register the two fixed v5 spanning trees. Verify the primary reports and colour reduction."""

import json
from functools import cache
from pathlib import Path

import networkx as nx
import numpy as np

from ..... import dynamics
from .....openwave.echo import compare
from ...cycle import panel

HERE = Path(__file__).resolve().parent
C = 1118
LEAF = 1104
N = 15
TITLES = ("early", "late")


@cache
def reg():
    bank, _, _, links = panel.load()
    compare.registration()
    path = compare.RUN / "catalogue/central.json"
    rows = json.loads(path.read_bytes())
    sites = bank["sites"]
    names = {v: i for i, v in enumerate(sites)}
    order = sorted(
        (x["depth"], *(names[i - panel.BASE] for i in x["owners"]))
        for x in rows
        if x["depth"] and all(i - panel.BASE in names for i in x["owners"])
    )
    assert len(sites) == N and sites == sorted(sites)
    assert len(order) == 16 and all(
        i < j and (sites[i], sites[j]) in links for _, i, j in order
    )
    return sites, order


def trees():
    sites, order = reg()
    for z in [order, order[::-1]]:
        g = nx.Graph()
        g.add_nodes_from(sites)
        picked = []
        for h, i, j in z:
            if not nx.has_path(g, sites[i], sites[j]):
                g.add_edge(sites[i], sites[j])
                picked.append((h, i, j))
        assert nx.is_tree(g) and g.degree(LEAF) == 1 and g.degree(C) in (2, 3)
        yield (
            sites,
            sorted(picked),
            [k for k, i in enumerate(sites) if g.degree(i) == 1 or i == C],
        )


def operation(tree):
    """Counted return from the calibrated single-colour block, in the chosen phase convention."""
    sites, edges, _ = tree
    X = np.eye(len(sites), dtype=complex)
    for _, i, j in edges:
        x, y = X[[i, j]]
        X[i], X[j] = (x + y - 1j * (x - y)) / 2, (x + y + 1j * (x - y)) / 2
    return X


def physical(tree):
    """Independent evolution through registered primary and release on the actual named sectors."""
    sites, edges, _ = tree
    active = [(i, j) for _, i, j in edges]
    labels = [k + panel.BASE for k in sites]
    named = [(labels[i], labels[j]) for i, j in active]
    common = None
    for j in range(N):
        word = [1] * N
        word[j] = 2
        [(key, weight)] = dynamics.primary(word, active, [0] * (N - 1)).items()
        assert list(key[0]) == word and not any(key[1]) and weight == 1
        if common is None:
            common = key[2]
        assert key[2] == common
    sector = dynamics.Sector(named, dict(zip(labels, word, strict=True)), [0] * (N - 1))
    assert len(sector.words) == N and not np.any(sector.fluxes)
    idx = [w.index(2) for w in sector.words]
    basis = np.eye(N)[:, idx].T
    columns = [sector.evolve(len(sector.layers), initial=v) for v in basis.T]
    step = basis.T @ np.stack(columns, axis=1)
    assert np.max(abs(step - operation(tree))) < 1e-12
    return step, sector.layers
