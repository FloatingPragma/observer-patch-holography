"""Check the physical instruments independently of the ten-line stationary control."""

from fractions import Fraction as F
import json

import numpy as np

from . import local_variations as m
from .history_check import compare

DATA = json.loads(m.OUT.read_bytes())


def test_replay_and_separation():
    compare(
        m.read(),
        DATA,
        (
            "reference",
            "immediately",
            "after_wait",
            "odd",
            "immediate_decoder_control",
            "calibrated",
        ),
    )
    loss = F(DATA["probability_error_bound"])
    assert loss < F(4, 10**8)
    eps = 2.041e-6
    assert abs(m.h.coefficients()[1:]).sum() * eps < 0.000071
    assert 8 * m.src.o.patch.prepare()[0] * eps < 0.00001
    for row, lo, hi in zip(DATA["trials"], (7.24, 6.70), (7.28, 6.73), strict=True):
        d = np.array(row["after_wait"]) - DATA["reference"]
        shift, i, o = np.array(row["calibrated"]) / m.UNIT
        assert shift > 0.05
        np.testing.assert_allclose(
            m.decode(d / m.UNIT), [shift, i, o], atol=4e-9, rtol=0
        )
        assert lo * (i + 0.00001) < o - 0.000071 and o + 0.000071 < hi * (i - 0.00001)
        assert abs(row["immediate_decoder_control"][2] / m.UNIT - o) > 0.019


def test_stationary_comparison_in_one_binary_block():
    # Work before the common rotation average. Each line then occurs with
    # binary multiplicity 6,4 or 2. Restore all 192 labels for the entropy.
    ref, gates = m.src.o.model(2)
    ids = [i for i in range(32) if i.bit_count() == 2]
    ix = np.ix_(ids, ids)
    a, b = [g[ix] for g in gates]
    f = b @ a
    z, v = np.linalg.eig(f)
    v = v[:, np.argsort(z.real)]
    panel = m.branch_bounds.read()
    ranks = np.array(panel["ranks"])
    binary = np.array([{21: 6, 24: 4, 15: 2}[k] for k in ranks])

    def populations(rho):
        return binary * np.diag(v.conj().T @ rho @ v).real

    base = populations(ref[0][ix])
    np.testing.assert_allclose(sum(base), 1, atol=1e-12, rtol=0)
    for row in DATA["trials"]:
        rho = ref[0][ix]
        eye = np.eye(10)
        for link, gate in [(3, a), (2, b)]:
            if link in row["measured_links"]:
                swap = m.src.o.swaps(2)(link - 1, link)[ix]
                odd = (eye - swap) / 2
                after = odd @ rho @ odd + (eye - odd) @ rho @ (eye - odd)
                assert np.linalg.norm(gate @ odd - odd @ gate) < 1e-12
                assert np.linalg.norm(after - rho) > 1e-5
                rho = after
            rho = gate @ rho @ gate.conj().T
        dw = populations(rho) - base
        assert abs(sum(dw)) < 1e-12
        x, y = dw @ np.array(panel["xy"]) / panel["scale"]
        price = np.pi / 2 * (x + y)
        middle = 2 * m.src.o.patch.prepare()[0] * (x + 6 * y) / 7
        whole = -dw @ np.log(base / ranks)
        np.testing.assert_allclose(
            np.array(row["calibrated"]) / m.UNIT,
            [price, middle, whole],
            atol=5e-9,
            rtol=0,
        )
