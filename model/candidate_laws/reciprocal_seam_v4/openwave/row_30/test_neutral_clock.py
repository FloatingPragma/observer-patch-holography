"""Check the full joint motion, exact rank bound and an incomplete detector."""

import json
from pathlib import Path

import numpy as np

from ...runner import check
from . import neutral_clock as n

DOC = json.loads(Path(n.__file__).with_suffix(".json").read_bytes())


def test_fresh_copy_and_clock_controls():
    check(n.read(), DOC)
    base = json.loads(Path(n.waves.__file__).with_suffix(".json").read_bytes())
    for key in ("release", "manifest_sha256", "archive_sha256", "holders"):
        assert DOC[key] == base[key]
    for guide, original in zip(DOC["comparisons"], base["charged"], strict=True):
        assert guide["f"] == original["f"]
        for q in guide["trials"]:
            u = next(r for r in original["records"] if r["pitch"] == q["k"])
            joint = np.array(q["joint_returns"])
            weight = q["uniform_pass"]
            np.testing.assert_allclose(
                joint, weight * np.array(u["returns"]), atol=1e-14, rtol=0
            )
            a, b = [(5 * sum(t) - 1) / 2 for t in q["returns"]]
            err = b - (2 * a - 1) ** 2
            if q["neutral"] == "even":
                np.testing.assert_allclose(
                    q["returns"], u["returns"], atol=1e-14, rtol=0
                )
                np.testing.assert_allclose(
                    q["fringes"], u["fringes"], atol=1e-14, rtol=0
                )
                assert abs(err) < 1e-13 and abs(1 - q["first_match"]) < 1e-14
            elif q["neutral"] == "alternating":
                assert abs(q["first_match"] - 37 / 45) < 1e-14
                assert abs(weight - 1 / 81) < 1e-14 and err > 0.18
            else:
                assert abs(q["first_match"] - 193 / 225) < 1e-14
                assert abs(weight - 49 / 81) < 1e-14 and err > 0.53
    assert DOC["absolute_rest_energy"] is None


def test_factorization_and_protected_motion():
    links = n.waves.wiring(False)
    overlap = np.kron(np.eye(10), np.ones((9, 1)) / 3)
    for f in (-1, 0):
        sector, order, ref, ix = n.sectors(links, f)
        joint = n.layers(sector, order)
        plain = n.layers(ref, ix)
        for a, b in zip(joint, plain, strict=True):
            np.testing.assert_allclose(a @ overlap, overlap @ b, atol=2e-14, rtol=0)
        controlled = np.zeros((90, 90), complex)
        for j, v in enumerate(n.rotations(1)):
            z = slice(18 * j, 18 * (j + 1))
            controlled[z, z] = np.kron(np.eye(2), v)
        np.testing.assert_allclose(
            joint[0], np.kron(plain[0], np.eye(9)) @ controlled, atol=2e-14, rtol=0
        )


def test_integer_bound_all_populations():
    # V is a product of four disjoint half exchanges, exact in sixteenths.
    for count in range(1, 5):
        v = 16 * sum(n.rotations(count))
        a, b = (t.astype(np.int64) for t in (v.real, v.imag))
        assert np.array_equal(a + 1j * b, v)
        assert max(abs(a).max(), abs(b).max()) <= 80 and len(a) <= 126
        assert np.all(v.sum(axis=1) == 80) and np.all(v.sum(axis=0) == 80)
        # 6400 times the loss operator less 284 I on sum-zero vectors.
        g = 6116 * np.eye(len(a), dtype=np.int64) - a.T @ a - b.T @ b
        h = b.T @ a - a.T @ b

        def restrict(t):
            return t[:-1, :-1] - t[:-1, -1:] - t[-1:, :-1] + t[-1, -1]

        g, h = map(restrict, (g, h))
        m = np.block([[g, -h], [h, g]])
        assert np.array_equal(m, m.T)
        # Numerics only choose a candidate congruence. Integer strict diagonal
        # dominance with positive diagonal proves positivity and full rank.
        r = np.rint(50000 * np.linalg.inv(np.linalg.cholesky(m))).astype(np.int64)
        assert int(abs(m).max()) * (int(abs(r).max()) * len(m)) ** 2 < 2**62
        z = r @ m @ r.T
        assert np.array_equal(z, z.T) and abs(z).max() < 10**10
        assert np.all(2 * z.diagonal() > abs(z).sum(axis=1))


def test_two_endpoints_can_miss_neutral_disturbance():
    ops = n.rotations(2)
    _, s, w = np.linalg.svd(np.vstack([ops[0] - ops[-1], np.ones(len(ops[0]))]))
    assert sum(s < 1e-12) == 3
    c = w[-1].conj()
    assert abs(c.sum()) < 1e-12
    assert np.linalg.norm((ops[0] - ops[-1]) @ c) < 1e-12
    assert np.linalg.norm((sum(ops) / 5) @ c) ** 2 < 1 - 284 / 6400
