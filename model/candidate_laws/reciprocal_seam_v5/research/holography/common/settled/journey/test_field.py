"""Independent factor replay of the full word dynamics and the regional observables."""

import numpy as np
from scipy.linalg import expm

from . import certify as cert
from . import free as f
from . import ordered as o
from . import quantum as q
from .test_readings import assert_same, saved


def test_entropy_tables():
    assert_same(o.build(), saved("ordered"))
    assert_same(f.compare(), saved("free"))
    assert_same(q.build(), saved("quantum"))
    proof = cert.verify()
    assert_same(proof, saved("certificate"))
    for n, data in proof.items():
        table = saved("quantum")["responses"][str(n)]
        for column in ("weights_N_X_Y_Z", "fair_entropy", "fair_action"):
            assert_same(data[column], table[column])
        v = np.array(data["fixed_N_X"])
        assert abs(v @ table["pulse_slope"]) < 1e-11
        assert abs(v @ table["input_slope"] - data["entropy_at_fixed_N_X"]) < 1e-11
        G, B, D, _, _ = np.array(table["readings"]).T
        w = np.array([0.25 - 0.1 * v, 0.25 + 0.1 * v])
        assert w.min() > 0 and np.allclose(w.sum(axis=1), 1.0)
        assert abs(np.diff((w @ (B + D)) / (w @ G))[0]) < 1e-12


def test_all_1680_words():
    z, guard, pos, u = f.setup()
    coherent = u.copy()
    marked = abs(u) ** 2
    sharp = saved("ordered")["responses"]
    bare = saved("free")["epochs"]
    for n in range(1, 17):
        for j, layer in enumerate(z.layers):
            if j + 1 == len(z.layers):
                at = guard & (pos[:, 4] | pos[:, 5])
                if str(n) in sharp:
                    target = sharp[str(n)]
                    assert (
                        np.max(abs(marked[at].sum(axis=0) - target["joint_BD"])) < 1e-12
                    )
                    assert (
                        np.max(abs(marked[guard].sum(axis=0) - target["guard"])) < 1e-12
                    )
                if str(n) in bare:
                    assert_same(f.read(z, guard, pos, coherent), bare[str(n)])
            blocks = f.pulse.layer(z, layer)
            for perm, no, yes in blocks:
                marked = (
                    abs(no[:, None]) ** 2 * marked
                    + abs(yes[:, None]) ** 2 * marked[perm]
                )
                coherent = no[:, None] * coherent + yes[:, None] * coherent[perm]
            coherent = coherent * np.exp(-1j * z.electric[:, None])
    assert np.max(abs(coherent.conj().T @ coherent - np.eye(4))) < 1e-11


def test_analyzer():
    # A,B,D confirmed as vacant, neutral, vacant or vacant, vacant, neutral.
    a, b, d = 0, 1, 2
    z = o.e.s.dynamics.Sector([(a, b), (b, d)], {a: 0, b: 4, d: 0}, [0, 0])
    ix = [w.index(4) for w in z.words]
    U, V = [expm(-1j * z._generator([j])) for j in (0, 1)]
    delta = np.diag([int(i == b) - int(i == d) for i in ix])
    pair = [ix.index(b), ix.index(d)]

    def read(t):
        return (t.conj().T @ delta @ t)[np.ix_(pair, pair)]

    assert np.max(abs(read(V) - 2 * read(V @ U) - q.X[1:, 1:])) < 1e-12
    assert np.max(abs(-read(V) - q.Y[1:, 1:])) < 1e-12


def test_finite_entropy_change():
    z, g, pos, u = f.setup()
    xfers = saved("certificate")
    for n in range(1, 5):
        for j, l in enumerate(z.layers):
            if j == len(z.layers) - 1 and str(n) in xfers:
                block, _reads = q.measure(z, g, pos, u)
                x = xfers[str(n)]

                def S(eps, block=block, x=x):
                    p = 0.25 + eps * np.array(x["fixed_N_X"])
                    r = np.einsum("i,ijk->jk", p, block)
                    w = np.linalg.eigvalsh(r) / np.trace(r).real
                    return -w @ np.log(w)

                assert (
                    abs(
                        (S(0.00001) - S(-0.00001)) / 0.00002 - x["entropy_at_fixed_N_X"]
                    )
                    < 1e-8
                )
            u = q.expm_multiply(f.pulse.generator(z, l), u)


def test_matched_current():
    from . import held

    report = saved("held")
    assert_same(held.build(), report)
    c = report["certificate"]
    z, guard, pos, u = f.setup()
    v = np.column_stack((u, u @ held.rotate()))
    ops = [f.pulse.generator(z, layer) for layer in z.layers]
    for op in ops + ops[:-1]:
        v = q.expm_multiply(op, v)
    block, read = q.measure(z, guard, pos, v)
    g, b, d, one, aux = read.T
    direction = np.array(c["direction"])
    assert (
        np.max(abs(np.array([np.ones(8), g, b, d, one - 2 * aux]) @ direction)) < 1e-11
    )
    p = 1 / 8 + np.array([[-0.1], [0.1]]) * direction
    assert p.min() > 0
    eig = np.linalg.eigvalsh(np.einsum("ti,ijk->tjk", p, block))
    eig /= eig.sum(axis=1, keepdims=True)
    assert (
        abs(np.diff(-(eig * np.log(eig)).sum(axis=1))[0] - c["entropy_contrast"])
        < 1e-11
    )
    assert abs(-one @ direction / g.mean() - c["current_slope"]) < 1e-11
    probs = held.measure()
    estimate = sum((probs[j][:, 1] - probs[j][:, 0]) / 2 for j in (1, 3))
    assert abs(np.diff(p @ estimate)[0] - c["per_attempt_D_contrast"]) < 1e-11
    assert abs(np.diff(p @ probs[0][:, 1])[0] - c["per_attempt_D_contrast"]) < 1e-11
