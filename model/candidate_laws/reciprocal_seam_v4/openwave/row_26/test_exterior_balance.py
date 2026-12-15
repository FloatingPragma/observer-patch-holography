"""Ordered entropy, independent end flags and full guide controls."""

import json
from math import log

import numpy as np
from scipy.linalg import expm

from . import exterior_balance as m, six_radii

DATA = json.loads(m.OUT.read_bytes())


def close(x, y, tol=4e-12):
    np.testing.assert_allclose(x, y, atol=tol, rtol=0)


def step(ket, edges, angle=np.pi / 4):
    word = ket.reshape((3,) * 6)
    for j in edges:
        word = (
            np.cos(angle) * word + 1j * np.sin(angle) * word.swapaxes(j, j + 1)
        ) * np.exp(-1j * angle)
    return word.ravel()


def test_registered_reference_and_held_next_visit():
    # Six initial columns, then the actual two matchings. No imposed alternating marginals.
    e = list(m.eigenvectors())
    w = m.ref.certificate()
    assert min(w) > 0.034
    close(sum(w), 1)
    close(w, np.array(DATA["weights"]) / m.UNIT, 6e-12)
    chart = six_radii.chart()
    assert list(chart["holders"]) == DATA["chart"]["holders"]
    assert chart["priorities"] == [22, 21, 24, 1, 2] and all(chart["bridges"])
    assert chart["manifest_sha256"] == DATA["chart"]["manifest_sha256"]
    maps = {k: [] for k in "BA"}
    changed = np.zeros((27, 27), complex)
    for v in e:
        middle = step(v, (0, 2, 4))
        close(abs(np.vdot(v, step(middle, (1, 3)))), 1)
        for origin, y in [("B", v), ("A", middle)]:
            y = y.reshape((3,) * 6)
            maps[origin].append(
                [
                    np.moveaxis(y, (i, i + 1, i + 2), (0, 1, 2)).reshape(27, 27)
                    for i in (1, 2)
                ]
            )
    # Check the whole twirl, including chirality and coherences omitted by pair signs.
    frames = list(m.frames())
    rot = np.array([np.kron(u, np.kron(u, u)) for u, _ in frames])
    weights = np.array([x for _, x in frames])
    assert len(weights) == 186 and min(weights) > 0
    close(weights.sum(), 1)
    for origin in "BA":
        target = expm(-m.BETA * m.ordered(origin))
        target /= np.trace(target)
        for side in range(2):
            q = w[-1] * np.eye(27, dtype=complex) / 27
            for coeff, terms in zip(w[:-1], maps[origin], strict=True):
                t = terms[side]
                q += coeff * (t @ t.conj().T)
            whole = np.einsum(
                "i,ijk->jk", weights, rot @ q @ rot.conj().transpose(0, 2, 1)
            )
            if side:
                rev = np.arange(27).reshape((3,) * 3).transpose(2, 1, 0).ravel()
                whole = whole[np.ix_(rev, rev)]
            close(whole, target)
            if origin == "B" and side == 0:
                changed = whole
        assert abs(np.trace(target @ m.ordered(origin)).real - 0.57550638267) < 1e-10
    # Keep the preparation. Removing the exchanges leaves the wrong sign
    # for the next ordered score, even though all pair means still agree.
    assert np.trace(changed @ (m.ordered("A") - m.ordered("B"))).real > 0.30
    before = m.reference()
    after = m.A.conj().T @ before @ m.A
    for rho, origin in [(before, "B"), (after, "A")]:
        q = m.ordered(origin)
        expected = expm(-m.BETA * q)
        for actual in m.triples(rho):
            close(actual, expected / np.trace(expected))


def embed(o, left):
    x = np.arange(81).reshape((3,) * 4).transpose(3, 2, 1, 0).ravel()
    a = np.kron(o, m.ONE)
    return a if left else a[np.ix_(x, x)]


def test_end_reader_every_direction():
    # Independent effect calculation. The four conditional letters y,z,t,x
    # are perfect, noisy, noisy, perfect. No eigenstate or mixture restriction.
    tests = np.zeros((3, 81, 81), complex)
    for f in m.end.guide.bases():
        for v in f.T:
            p = np.outer(v, v.conj())
            n = (m.ONE + p) / 4
            for j, factors in enumerate(
                [(p, n, m.ONE, m.ONE), (m.ONE, n, n, m.ONE), (m.ONE, m.ONE, n, p)]
            ):
                tests[j] += np.kron(np.kron(*factors[:2]), np.kron(*factors[2:])) / 4
    v, u, w = m.MID.conj().T @ tests @ m.MID
    close(m.detector(), [v, u, w])
    eye = np.eye(81)
    b = embed(m.ordered("B"), True)
    c = embed(m.ordered("B"), False)
    close(17 * eye - 48 * (v + 2 * u) / 3, b)
    close(17 * eye - 48 * (w + 2 * u) / 3, c)
    a = sum(embed(m.ordered("A"), side) for side in [True, False])
    close(m.A.conj().T @ (b + c) @ m.A, a)
    # A different weighting cannot preserve the same calibration on all probes.
    assert np.linalg.matrix_rank(tests.reshape(3, -1) - eye.ravel() / 3) == 3
    assert np.linalg.norm(17 * eye - 16 * (v + u + w) - (b + c) / 2) > 1
    for origin in "AB":
        basis = m.labels(origin)
        close(basis.conj().T @ basis, np.eye(27))
        close(
            basis.conj().T @ m.ordered(origin) @ basis,
            np.diag(np.repeat(m.VALUES, m.RANKS)),
        )


def kl(x, y):
    k = x > 0
    return float(x[k] @ (np.log(x[k]) - np.log(y[k])))


def test_ceiling_receipt():
    actual = m.report()
    assert DATA["chart"] == actual["chart"]
    values = np.repeat(m.VALUES, m.RANKS)
    r = np.exp(-m.BETA * values)
    r /= r.sum()
    t = m.flags(1 / 3 + (1 - r @ values) / 48)
    gain = DATA["gain"] / m.UNIT
    close(gain, 432 * m.BETA / log(t[2] / t[1]), 1e-10)
    for origin, group in actual["records"].items():
        for name, row in group.items():
            stored = DATA["records"][origin][name]
            for key, value in row.items():
                close(value, stored[key], 2)
            x = np.array(stored["labels"]) / m.UNIT
            y = np.array(stored["flags"]) / m.UNIT
            q = np.array(stored["scores"]) / m.UNIT
            close(x.sum(axis=1), np.ones(2), 1e-10)
            close(x @ values, q, 1e-10)
            close(y, m.flags(1 / 3 + (1 - q.mean()) / 48), 1e-10)
            slack = sum(kl(z, r) for z in x) / 2 + gain * kl(y, t)
            close(stored["slack"] / m.UNIT, slack, 1e-8)
            if name == "reference":
                close(slack, 0, 1e-8)
            else:
                assert slack > 0.04
        plus, minus = group["motion_plus"], group["motion_minus"]
        assert abs(sum(plus["scores"]) - sum(minus["scores"])) == m.UNIT
        assert (
            abs(group["sum"]["scores"][0] - group["difference"]["scores"][0])
            > 0.068 * m.UNIT
        )
        assert group["sum"]["scores"][1] == group["difference"]["scores"][1]


def test_detector_gain_is_not_universal():
    g = DATA["records"]["B"]
    r = 9 * g["reference"]["flags"][1] / m.UNIT
    diff = (g["difference"]["flags"][1] - g["sum"]["flags"][1]) / m.UNIT
    close(-432 * diff, 0.034230289, 6e-9)
    for keep, target in [(1, 305.42220514), (0.5, 592.96655)]:
        p = keep * r + (1 - keep) / 3
        k = 432 * m.BETA / (keep * log((1 - p) / p))
        close(k, target, 1e-5)
        # The success rate stays fixed. The blur changes the entropy slope.
        change = keep * diff
        close(k * log((1 - p) / p) * change, -m.BETA * 0.034230289, 3e-9)


def test_separate_entropy_slopes_and_negative_control():
    # Preserve the identities of the two triples through the A step.
    x, z = (
        embed(np.eye(27) - np.kron(m.end.TURN.real, m.ONE), side)
        for side in (True, False)
    )
    d = x - z
    for side in (True, False):
        q = embed(m.ordered("B"), side)
        other = embed(m.ordered("A"), not side)
        close(m.A.conj().T @ q @ m.A, other + (d if side else -d))

    values = np.repeat(m.VALUES, m.RANKS)
    r = np.exp(-m.BETA * values)
    r /= r.sum()
    base = m.flags((17 - r @ values) / 48)
    gain = DATA["gain"] / m.UNIT
    for origin, name, rho in m.preparations():
        if name not in ("reference", "sum", "difference"):
            continue
        close(np.vdot(rho, d), 0)
        row = DATA["records"][origin][name]
        v, u, w = np.array(row["end_matches"]) / m.UNIT
        ends = np.array([(v + 2 * u) / 3, (w + 2 * u) / 3])
        if origin == "A":
            ends = ends[::-1]
        for i, t in enumerate(ends):
            p = np.array(row["labels"][i]) / m.UNIT
            outside = m.flags(t)
            score = p @ values
            close(score, 17 - 48 * t, 5e-10)
            dh = m.entropy(p) - m.entropy(r)
            de = m.entropy(outside) - m.entropy(base)
            close(dh + gain * de, -kl(p, r) - gain * kl(outside, base), 2e-9)
            # The observed labels need not resolve coherences. Check the
            # entropy derivative using the full marginal on a separate path.
            ref = expm(-m.BETA * m.ordered(origin))
            ref /= np.trace(ref)
            delta = m.triples(rho)[i] - ref
            step = 1e-5
            plus, minus = (
                m.entropy(np.linalg.eigvalsh(ref + s * delta)) for s in (step, -step)
            )
            close((plus - minus) / (2 * step), m.BETA * (score - r @ values), 2e-9)
    for group in DATA["records"].values():
        diff = (
            np.array(group["difference"]["scores"]) - group["sum"]["scores"]
        ) / m.UNIT
        close(diff, [0.06846057757, 0], 2e-10)
        # On 234 the pointer on the traced-out seat has no effect.
        close(group["difference"]["labels"][1], group["sum"]["labels"][1], 2)
