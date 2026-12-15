"""Check the cut, changed 27-label entropy, independent volumes and ruler exclusion."""

import json
import numpy as np
from flint import arb, ctx
from itertools import combinations
from . import mixed_area as m, ruler_area as a, past_price as w


def test_cut_and_scores():
    # The four joint letter probabilities follow by projecting 34 first and
    # measuring 12 later after the whole A visit. Use all 81 words.
    q = m.s.m.e
    before = m.s.full_reference("A")
    mid = m.L @ before @ m.L.conj().T
    after = m.R @ mid @ m.R.conj().T
    np.testing.assert_allclose(after, m.s.full_reference("B"), atol=2e-14, rtol=0)
    # Pull each two-vertex score to the one cut, without contraction.
    at = []
    for i, cut in enumerate("AB"):
        score = q.ordered(cut)
        if i == 0:
            op = m.L @ np.kron(score, np.eye(3)) @ m.L.conj().T
        else:
            rev = np.arange(27).reshape(3, 3, 3).transpose(2, 1, 0).ravel()
            op = m.R.conj().T @ np.kron(np.eye(3), score[np.ix_(rev, rev)]) @ m.R
        assert np.array_equal(op, m.ODD[-i] + 2 * m.ODD[3])
        at.append(np.trace(mid @ op).real)
    actual = m.letters(mid)
    joint = np.zeros((9, 9))
    for f in m.one_visit.bases():
        u = np.kron(f, f)
        for i, v in enumerate(u.T):
            x = np.kron(np.eye(9), np.outer(v, v.conj()))
            left = m.L @ m.R @ x
            final = left @ before @ left.conj().T
            marginal = final.reshape(9, 9, 9, 9).trace(axis1=1, axis2=3)
            joint[:, i] += (u.conj().T @ marginal @ u).diagonal().real / 4
    np.testing.assert_allclose(joint.ravel(), actual, atol=1e-14, rtol=0)
    assert max(abs(np.array(at) - 0.247884927)) < 1e-8
    # The W change assigns the same sign to the two readings at this cut.
    x = w.marginal(dict(w.stops())[1], [1, 2, 3, 4])
    at_cut = m.L @ x @ m.L.conj().T
    assert np.array_equal(
        np.einsum("kij,ji->k", m.ODD, at_cut), 486 * np.array([0, 1, -1, -1, 1, 0])
    )


def test_arms_and_reread():
    r = m.report()
    saved = json.loads(m.OUT.read_bytes())
    assert json.loads(json.dumps(r)) == saved
    x = np.indices((3,) * 4).reshape(4, 81)
    ref = np.array(saved["cases"]["reference"]["labels"]) / m.UNIT
    q = m.s.m.e
    levels = np.repeat(q.VALUES, q.RANKS)
    eye = m.EYE
    for key, row in saved["cases"].items():
        letter = np.array(row["letter"]) / m.UNIT
        assert min(letter) > 0 and abs(sum(letter) - 1) < 41 / m.UNIT
        odd = np.array([1 - 2 * letter[x[i - 1] == x[j - 1]].sum() for i, j in m.EDGES])
        np.testing.assert_allclose(
            odd, np.array(row["odd"]) / m.UNIT, atol=28 / m.UNIT, rtol=0
        )
        d = odd - np.array(saved["cases"]["reference"]["odd"]) / m.UNIT
        # Rebuild the altered uniform component from the actual preparations.
        change = 0
        for delta, p in zip(d, m.ODD, strict=True):
            if delta > 0:
                change += 1.5 * delta * (p / 27 - eye / 81)
            else:
                change -= 3 * delta * ((eye - p) / 54 - eye / 81)
        np.testing.assert_allclose(change, m.launch(d), atol=1e-16)
        np.testing.assert_allclose(
            np.einsum("ijk,kj->i", m.ODD, change), d, rtol=0, atol=1e-15
        )
        # All measured squared ranges placed directly by distances from site 1.
        D = np.zeros((4, 4))
        for (i, j), p in zip(m.EDGES, odd, strict=True):
            D[i - 1, j - 1] = D[j - 1, i - 1] = 1 + p
        G = (D[0, 1:, None] + D[0, None, 1:] - D[1:, 1:]) / 2
        pos = np.vstack([np.zeros(3), np.linalg.cholesky(G)])
        A = sum(
            np.linalg.norm(np.cross(pos[j] - pos[i], pos[k] - pos[i])) / 2
            for i, j, k in combinations(range(4), 3)
        )
        V = np.linalg.det(pos[1:]) / 6
        assert abs(A - row["surface"] / m.UNIT) < 1e-10
        assert abs(V - r["volume"] / m.UNIT) < 1e-10
        if key == "reference":
            continue
        sign = -1 if "-" in key else 1
        labels = np.array(row["labels"]) / m.UNIT
        np.testing.assert_allclose(
            (labels - ref) @ levels,
            sign / (5000 if key.startswith("matched") else 2500),
            atol=5e-11,
            rtol=0,
        )
        for i in (0, 1):
            value = sign * (q.entropy(labels[i]) - q.entropy(ref[i]))
            if key.startswith("matched"):
                assert 0.000241 < value < 0.000243
            else:
                assert 0.000482 < value < 0.000485
        if key.startswith("matched"):
            for a1, b1 in zip(
                a.invariants([1 + z for z in odd[:4]])[:3],
                a.invariants(
                    [1 + z / m.UNIT for z in saved["cases"]["reference"]["odd"][:4]]
                )[:3],
                strict=True,
            ):
                assert abs(a1 - b1) < 1e-10
            continue
        plus = 1 if key.startswith("near") else -1
        assert plus * sign * (A - r["area"] / m.UNIT) > 5e-6


def test_implicit_slopes_and_offsets():
    with ctx.workprec(160):
        x = m.reference()
        lo, hi = m.slopes(x)
        for results, expected in [
            (lo, (0.6398402, 0.01468567)),
            (hi, (-0.91745734, -0.03801885)),
        ]:
            for value, goal in zip(results, expected, strict=True):
                assert abs(value - goal) < arb("1e-6")
        for case in ("near", "far"):
            for sign in (-1, 1):
                u = arb(sign) / 2500
                p = m.varied(x, case, u, m.restore(x, case, u))
                assert sign * (1 if case == "near" else -1) * (
                    m.geometry(p)[1] - m.geometry(x)[1]
                ) > arb(".000005")
        a.certify(x)
        ref = a.invariants([v + 1 for v in x[:4]])
        for sign in (-1, 1):
            u = arb(sign) / 5000
            d = a.matched(x, u)
            changed = a.invariants(
                [v + w + 1 for v, w in zip(x[:4], d[:4], strict=True)]
            )
            for v, w in zip(changed[:3], ref[:3], strict=True):
                assert v.overlaps(w)
            assert (changed[3] - ref[3]).contains(u)
            assert max(abs(e) for e in d) < arb(".00022")
            assert sum(e**2 for e in d) < arb("1e-7")
        beta = m.s.calibration()[2]
        levels = [arb(0), (3 - arb(3).sqrt()) / 2, (3 + arb(3).sqrt()) / 2, arb(3)]
        den = sum(
            int(n) * (-beta * v).exp()
            for v, n in zip(levels, m.s.m.e.RANKS, strict=True)
        )
        assert (-beta * max(levels)).exp() / den > arb(".0018")


def test_symbolic_jacobian():
    import sympy as sp

    x = sp.symbols("a b c d")
    z = sp.symbols("z")
    J = sp.Matrix(a.rows(x))
    assert (J - sp.Matrix(a.invariants(x)).jacobian(x)).expand() == sp.zeros(4)
    h = 2 * x[0] + 2 * x[1] - x[2] - x[3]
    q = sp.cancel(J.det() / h)
    assert q.is_polynomial(*x)
    assert sp.Poly(q.subs({v: v + z for v in x}), z).degree() == 2
    assert sp.simplify(q.subs({v: -v for v in x}) + q) == 0
