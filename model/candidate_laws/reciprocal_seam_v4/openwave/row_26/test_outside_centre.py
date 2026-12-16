"""Direct branch probabilities and an independent terminal discrimination bound."""

from itertools import product
import json

import numpy as np
from . import outside_centre as oc

n = oc.n


def direct():
    # Embed the six-site table in the full binary tensor product. The
    # X and Y signs belong to the same copy. Retain the order of visits.
    ix = [sum((x // 4) << j for j, x in enumerate(w)) for w in n.WORDS]
    result = []
    for bits in product((0, 1), repeat=5):
        k = n.ID
        for i, b in zip((1, 3, 0, 2, 4), bits, strict=True):
            if i == 0:
                k = n.B @ k
            k = (n.ID + (-1) ** b * n.swap(i)) @ k / 2
        z = np.zeros((64, 64), complex)
        z[np.ix_(ix, ix)] = k @ k.conj().T / 20
        blocks = z.reshape(4, 4, 4, 4, 4, 4)
        result.append(np.einsum("ijkljm->iklm", blocks).reshape(16, 16))
    return np.asarray(result)


def test_conditional_laws():
    data = json.loads(oc.OUT.read_text())
    assert data["all_rules"] == oc.all_rules(oc.branches())
    assert data["support"] == oc.certificate(oc.branches())
    atlas = direct()
    for i in range(32):
        k = oc.branches()[i]
        np.testing.assert_allclose(
            atlas[i], oc.trace_inside(k @ k.conj().T) / 20, atol=1e-15
        )
    a, _, c, d = [atlas[list(q)].sum(axis=0) for q in oc.fw.BINS]
    h = 8 * (c + d) - 2.4 * a
    assert (
        np.linalg.eigvalsh(h).min() > -1e-12
        and np.linalg.matrix_rank(h, tol=1e-12) == 13
    )
    assert np.linalg.eigvalsh(h - 0.00001 * a).min() < -1e-10


def test_all_accessible_histories():
    r = direct()
    risk = {}
    for i in range(32):
        if not i & 2:
            delta = r[i] - r[i + 2]
            risk[i] = (
                np.trace(r[i] + r[i + 2]).real - sum(abs(np.linalg.eigvalsh(delta)))
            ) / 2
    low = 1.0
    high = 0.0
    for g, h in oc.shared.pairs():
        error = sum(p for i, p in risk.items() if (i in g) != ((i + 2) in g))
        low = min(error, low)
        z = 2 * r[list(g)].sum(axis=0) - 8 * r[list(h)].sum(axis=0)
        high = max(high, np.maximum(np.linalg.eigvalsh(z), 0).sum())
    assert abs(high - 31 / 80) < 1e-12
    assert 0.12241116 < low < 0.12241117


def test_endpoints_and_unprobed_control():
    saved = json.loads(oc.OUT.read_text())
    for name, d in oc.pair.differences().items():
        change = oc.pair.arm(d, oc.pair.HIGH) - oc.pair.arm(d, oc.pair.LOW)
        pos = n.B @ change @ n.B.conj().T
        assert np.max(abs(oc.trace_inside(pos))) < 1e-12
        # Record and then ignore both initial B signs.
        for i in (1, 3):
            pos = (pos + n.swap(i) @ pos @ n.swap(i)) / 2
        for i, side in [(0, "left"), (4, "right")]:
            equal = sum(
                pos[j, j].real for j, w in enumerate(n.WORDS) if w[i] == w[i + 1]
            )
            odd = np.vdot(n.P[i], pos).real
            assert abs(53 * equal + 42 * odd - np.vdot(n.Q, change)) < 1e-10
            np.testing.assert_allclose(
                [equal, odd], saved[side][name][:2], atol=1e-11, rtol=0
            )
