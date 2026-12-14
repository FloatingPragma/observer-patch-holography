import json
import numpy as np
from .history_check import compare
from . import history_control as h, history_entropy


def test_receipt_and_holdout():
    data = h.read()
    compare(
        data,
        json.loads(h.OUT.read_bytes()),
        ("returns", "plus_minus_whole_score", "central_repeat"),
    )
    a, b, c = np.array(data["returns"]) / h.UNIT
    assert np.all(a[:3] == c[:3]) and a[6] - c[6] > 0.001
    np.testing.assert_allclose((a + c) / 2, b, atol=1e-12, rtol=0)
    score = history_entropy.measure(c) - history_entropy.measure(a)
    assert abs(score - data["plus_minus_whole_score"] / h.UNIT) < 1e-10
    assert score < -0.0003


def test_marginals_and_direct_intervention():
    o = h.sh.family.o
    states, (a, b) = h.distributions()
    assert all(np.linalg.eigvalsh(r)[0] > -1e-13 for r in states)
    assert all(abs(np.trace(r) - 1) < 1e-13 for r in states)
    for r in states:
        rho = r
        for k in range(4):
            for j in range(3):
                j0 = [j, j + 1, j + 2]
                p = j0 + [i for i in range(5) if i not in j0]
                u = np.arange(243).reshape((3,) * 5).transpose(p).ravel()
                local = np.trace(
                    rho[np.ix_(u, u)].reshape(27, 9, 27, 9), axis1=1, axis2=3
                )
                ref = states[1] if k % 2 == 0 else a @ states[1] @ a.conj().T
                np.testing.assert_allclose(
                    local, o.region(ref, j, 3), rtol=0, atol=1e-13
                )
            rho = (a, b)[k % 2] @ rho @ (a, b)[k % 2].conj().T
    rates = []
    for rho in (states[0], states[-1]):
        match = 0
        for c in range(3):
            p = np.diag(np.arange(243) // 9 % 3 == c)
            t = p @ rho @ p
            for g in [a, b] * 3:
                t = g @ t @ g.conj().T
            match += np.trace(p @ t).real
        rates.append(match)
    assert 0.001005 < rates[0] - rates[1] < 0.001007
