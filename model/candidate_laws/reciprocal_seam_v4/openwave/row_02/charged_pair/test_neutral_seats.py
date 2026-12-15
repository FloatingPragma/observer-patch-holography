"""An integer block count and independent propagation on the whole guide."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from ....runner import check
from . import neutral_seats as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
SOURCE = json.loads(Path(m.send_line.__file__).with_suffix(".json").read_bytes())


def test_complete_experiment():
    check(m.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    for value in DATA["panels"]:
        assert (value["parked_neutrals"][49]-value["first_setting"][49])/m.SCALE > .40
    with pytest.raises(ValueError, match="separation"):
        m.certify(np.full((64, 169), m.SCALE//2))


def test_exact_multiplicities_on_the_thirteen_preparations():
    # In unnormalized coordinates take one representative for each orbit.
    # Every transposition has the same total count into each target orbit
    # after summing the full conjugacy class.
    table = np.zeros((13, 13), dtype=np.int64)
    for u in combinations(range(1, 8), 3):
        i = m.LABELS.index(m.counts(u))
        row = np.zeros(13, dtype=np.int64)
        for a, b in combinations(range(1, 8), 2):
            v = [a+b-j if j in (a, b) else j for j in u]
            row[m.LABELS.index(m.counts(v))] += 1
        if table[i].any():
            assert np.array_equal(table[i], row)
        table[i] = row
    values = (21, 14, 9, 6)
    identity = np.eye(13, dtype=np.int64)
    for a, size in zip(values, (1, 3, 5, 4), strict=True):
        p, den = identity, 1
        for b in values:
            if b != a:
                p = p @ (table-b*identity)
                den *= a-b
        assert np.array_equal(table @ p, a*p)
        assert np.trace(p) == size*den
    assert m.DIM == 1+3**2+5**2+4**2


def direct(f):
    """Use all 280 columns, one exponential per layer and the ideal lower ray."""
    d = (2*f+3)/72
    g = np.pi/4
    costs = np.diag([d if i % 2 else -d for i, _ in m.WORDS])
    step = np.eye(len(costs))
    for parity in (0, 1):
        layer = costs.copy()
        for k in range(parity, 7, 2):
            order = np.arange(8)
            order[k:k+2] = [k+1, k]
            for j, (i, u) in enumerate(m.WORDS):
                target = order[i], tuple(sorted(order[list(u)]))
                layer[j, j] += g
                layer[j, m.INDEX[target]] -= g
        step = expm(-1j*layer) @ step
    line = np.linalg.eigh([[-d, -g], [-g, d]])[1][:, 0]
    v = np.einsum("i,ijk->jk", line, m.carriers())
    hits = []
    for _ in range(m.STOPS):
        v = step @ v
        yes = v[[i == 0 for i, _ in m.WORDS]]
        hits.append(yes.conj().T @ yes)
    return np.array(hits)


def test_all_charge_effects_and_the_unmarked_alternative():
    # Uniform over all 35 neutral placements separately at either lower site.
    symmetric = m.carriers()[0].sum(axis=0)/np.sqrt(35)
    for row in SOURCE["panels"]:
        effects = m.effects(row)
        assert np.max(abs(effects-direct(row["field"]))) < 1e-10
        scalar = m.effects(row, neutral=False)
        rates = symmetric @ effects @ symmetric
        assert np.max(abs(effects @ symmetric-rates[:, None]*symmetric)) < 1e-11
        assert np.max(abs(scalar-rates[:, None, None]*np.eye(13))) < 1e-11
        with pytest.raises(ValueError, match="separation"):
            m.certify(m.frequencies(scalar))
        # Verify the sign convention for the imaginary input columns.
        i, j = np.triu_indices(13, 1)
        states = (np.eye(13)[i]+1j*np.eye(13)[j])/np.sqrt(2)
        actual = np.einsum("xi,nij,xj->nx", states.conj(), effects, states)
        assert np.max(abs(actual-m.frequencies(effects)[:, -78:]/m.SCALE)) < 5.1e-8
