"""Lift the colour triple and test the bound with additional neutral orderings."""

from itertools import permutations
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.sparse import csr_matrix, diags, eye
from scipy.sparse.linalg import eigsh, expm_multiply

from ....runner import check
from . import singlet as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_complete_reading():
    check(m.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    assert DATA["panels"][2]["registered"]["response"] > 2.62
    assert DATA["panels"][2]["slow"]["response"] < -.026
    for row in DATA["panels"]:
        price, swaps = m.operators(row["field"])
        lap = 7*eye(m.SIZE, dtype=np.int64, format="csr")-sum(swaps)
        with pytest.raises(ValueError, match="price"):
            m.certify(price, lap, np.ones(m.SIZE), row["floor"])
        # A separate, looser bound from the exterior cube of the path.
        kinetic = np.pi/4*sum(1-np.cos(j*np.pi/8) for j in range(3))
        assert kinetic+min(price)/216 > .09


def test_all_colour_components_have_the_signed_action():
    signed = m.operators(-1)[1]
    orders = list(permutations((1, 2, 3)))
    amplitudes = [(-1)**sum(a > b for i, a in enumerate(z) for b in z[i+1:]) for z in orders]
    basis = []
    for x in m.WORDS:
        for colours in orders:
            seq = iter(colours)
            basis.append(tuple(next(seq) if i == 1 else i for i in x))
    lookup = {w: i for i, w in enumerate(basis)}
    full = np.arange(6*m.SIZE)
    lift = csr_matrix((amplitudes*m.SIZE, (full, full//6)), shape=(len(full), m.SIZE))
    for j in range(7):
        dst = [lookup[w[:j]+(w[j+1], w[j])+w[j+2:]] for w in basis]
        assert (lift[dst]-lift @ signed[j]).nnz == 0


def test_independent_larger_inventory():
    words = sorted(set(permutations((0, 0, 1, 1, 1, 4, 5, 5))))
    n = len(words)
    assert n == 1680
    lookup = {x: j for j, x in enumerate(words)}
    swaps = []
    for j in range(7):
        dst = [lookup[w[:j]+(w[j+1], w[j])+w[j+2:]] for w in words]
        sign = [-1 if w[j:j+2] == (1, 1) else 1 for w in words]
        swaps.append(csr_matrix((sign, (range(n), dst)), shape=(n, n)))
    for row in DATA["panels"]:
        f = row["field"]
        # Count from the right boundary. The neutral partner contributes zero.
        charges = np.array([[{0: 0, 1: 1, 4: 0, 5: -3}[i] for i in w] for w in words])
        writes = [f, -3-f]*3+[f]-np.cumsum(charges[:, :0:-1], axis=1)[:, ::-1]
        cost = (np.sum(writes**2, axis=1)-3.5*(f**2+(3+f)**2))/108
        mid = diags(cost)+np.pi/8*(7*eye(n)-sum(swaps))
        low, high = np.array(row["floor"])/m.GRID
        assert low < eigsh(mid, k=1, which="SA", v0=np.ones(n), return_eigenvectors=False)[0] < high
        # Sharp trial embedded as the uniform placement of one upper.
        v = np.array([tuple(0 if i == 4 else i for i in w) == m.SHARP
                      for w in words], dtype=float)/np.sqrt(3)
        for key, rate in (("registered", np.pi/4), ("slow", np.pi/64)):
            a = diags(cost)+rate*(4*eye(n)-sum(swaps[::2]))
            b = diags(cost)+rate*(3*eye(n)-sum(swaps[1::2]))
            u = expm_multiply(-1j*a, v)
            assert abs((v @ a @ v + u.conj() @ b @ u)/2-row[key]["response"]) < 2e-9
