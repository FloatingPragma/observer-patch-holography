"""Finite repeated launches of the ordered reference and all pair settings."""

import json
from functools import partial
from itertools import combinations

import numpy as np
from . import steady_source as s, exterior_balance as e


close = partial(np.testing.assert_allclose, rtol=0)


def interior(rho):
    return (
        rho.reshape(3, 81, 3, 3, 81, 3).trace(axis1=0, axis2=3).trace(axis1=1, axis2=3)
    )


def sweep(x):
    for visits in (s.A, s.B):
        x = s.step(s.step(x, visits).conj().T, visits).conj().T
    return x


def test_reference_and_endpoints():
    rho = s.reference()
    assert e.ref.certificate()[-1] > 0.034
    assert abs(np.trace(rho) - 1) < 2e-14
    close(sweep(rho), rho, atol=2e-14)
    close(e.A @ interior(rho) @ e.A.conj().T, e.reference(), atol=2e-14)
    close(
        s.measure(rho),
        [
            0.09140125617,
            0.24205256325,
            0.24205256325,
            0.24205256325,
            0.09140125617,
            0.57550638267,
            0.57550638267,
        ],
        rtol=0,
        atol=1e-10,
    )

    # Read each ordered triple at age zero, and test the pooled
    # end comparison on two further stops without measuring in flight.
    left, mid, right = e.detector()
    effect = (left + 4 * mid + right) / 54
    d = s.tangent()

    def initial(x):
        return np.array(
            [np.vdot(e.ordered("A"), y).real for y in e.triples(interior(x))]
        )

    close(initial(d), [4 / 9, -4 / 9], atol=1e-13)
    close(s.measure(d)[5:], [0.13111793833] * 2, rtol=0, atol=2e-10)
    for pair, dq, dwall, total, q0 in [
        ((1, 3), 0.01178410, 0.00491902, 0.06846058, 0.034230289),
        ((1, 4), -0.02156433, 0.00585007, 0, 0),
    ]:

        def delta(coherent):
            a, b = [
                e.shared_pointer.pointer(rho, s.WORDS.T, pair, k, coherent)[1]
                for k in (-1, 1)
            ]
            return a - b

        assert not np.any(delta(False))
        x = delta(True)
        close(initial(x).mean(), q0, atol=1e-9)
        z = s.measure(x)
        close(z[[0, 5, 6]], [dwall, dq, dq], atol=1e-8)
        close(10 * z[0] + 4 * z[1] + 2 * z[2], total, atol=1e-8)
        for _ in range(3):
            observed = np.vdot(effect, e.A @ interior(x) @ e.A.conj().T).real
            close(-432 * observed, initial(x).mean(), atol=1e-13)
            x = sweep(x)
            close(s.measure(x), z, atol=1e-13)


def test_static_action_all_inputs():
    y = s.steady()
    close(y[:3], y[4::-1][:3], atol=1e-13)
    close(y[5], y[6], atol=1e-13)
    h = np.array([1, 0, 1, 1, 0, 1])
    price = np.einsum("i,ijk->jk", (h[1:] + h[:-1]) / 2, y[:5])
    close(y[5], price, atol=1e-13)
    # The exact finite positive weights sum to one. Applying the delay again
    # leaves all of the tested scores unchanged.
    assert abs(sum(s.weights()) - 1) < 1e-14
    for a in y:
        close(sweep(a), a, atol=1e-13)


def test_pair_reports():
    r = s.report()
    stored = json.loads(s.OUT.read_bytes())
    assert set(r["arms"]) == {"%d%d" % p for p in combinations(range(6), 2)}
    for field in ("scale", "weights", "steady", "odd"):
        assert stored[field] == r[field]
    for field in ("reference", "opposed_slope"):
        close(stored[field], r[field], atol=2, rtol=0)
    for key, pair in r["arms"].items():
        for x, y in zip(pair, stored["arms"][key], strict=True):
            for k in x:
                close(x[k], y[k], atol=2, rtol=0)
            p = 3 - 4 * np.asarray(y["repeat"]) / r["scale"]
            q = np.asarray(y["central"]) / r["scale"]
            close(p, p[::-1], atol=1e-10, rtol=0)
            close(q, p[:3].sum(), atol=1e-10, rtol=0)
            close(y["flag"] / r["scale"], (17 - q) / 432, atol=1e-11, rtol=0)
