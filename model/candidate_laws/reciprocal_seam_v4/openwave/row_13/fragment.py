"""First colour encounter after the two-determinant pass. Tests below."""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh
import sympy as sp

from . import escape as e

G = np.pi / 4
HERE = Path(__file__).parent
V = sp.Matrix(
    [
        [1, 1 - 2 * sp.I, -1 + sp.I],
        [1 + sp.I, 1, -1 - 2 * sp.I],
        [-2 - 2 * sp.I, -2 + 2 * sp.I, 1 + 2 * sp.I],
        [-2, 2 + 2 * sp.I, -1 + 2 * sp.I],
    ]
).T


def transfer(delta):
    w = np.hypot(G, delta / 216)
    return float((G * np.sin(w) / w) ** 2)


def charges(word):
    return np.asarray(e.m.Q)[["0CccUL".index(k) for k in word]]


def price(word):
    return int((charges(word).cumsum() ** 2).sum())


def evolve(patterns, layers):
    # Before link 5 fires, each side retains its own determinant. A colour
    # exchange within either half contributes the minus sign on that side.
    start = [a + "00" + b for a, b in product(patterns, repeat=2)]
    arms = dict(zip(start, np.eye(16), strict=True))
    for layer in layers[:3]:
        arms = {s: x * np.exp(-1j * price(s) / 108) for s, x in arms.items()}
        for k in layer:
            new = {}
            for word, x in arms.items():
                pair = word[k : k + 2]
                other = word[:k] + pair[::-1] + word[k + 2 :]
                if other == word:
                    new[word] = new.get(word, 0) + (-1j if pair == "CC" else 1) * x
                    continue
                d = (price(other) - price(word)) / 216
                w = np.hypot(G, d)
                u = np.exp(-1j * (G + d)) * x
                new[word] = new.get(word, 0) + (np.cos(w) + 1j * d * np.sin(w) / w) * u
                new[other] = new.get(other, 0) + 1j * G * np.sin(w) / w * u
            arms = new
    return {s: x for s, x in sorted(arms.items()) if s[5:7] == "CC"}


def responses(x):
    # The compact minimum only sees the 2 by 2 corner, modulo one dark product.
    return sp.Matrix.vstack(x[8, :] + sp.I * x[9, :], x[12, :], x[13, :])


def squared(a):
    return (a.H * a).diagonal().applyfunc(sp.expand)


def collision(a, t, s):
    # Divide the encounter probability by t², the two vacancy transfers.
    mix = sp.Matrix([[1, sp.I], [sp.I, 1]])
    result = sp.zeros(1, a.cols)
    for j in (8, 12):
        y = mix * a[j : j + 2, :]
        result += (squared(y[0, :]) + s * squared(y[1, :])) / 2
        result += t * (squared(a[j + 2, :]) + s * squared(a[j + 3, :]))
    return result


def certificate(x, scale):
    y = responses(x)
    # Prove the range margin before matching any particular launch weights.
    # The entries of x and y are still in integer units of 1/scale.
    for block in (y[:, :3], y[:, 3:]):
        margin = block.H * block - (sp.Rational(3, 2000) * scale) ** 2 * sp.eye(3)
        for j in range(1, 4):
            assert margin[:j, :j].det(method="domain-ge") > 0
    p = (y[:, 3:].inv() * y[:, :3] * V).applyfunc(sp.expand)
    assert (y[:, 3:] * p - y[:, :3] * V).applyfunc(sp.expand).is_zero_matrix
    a, b = x[:, :3] * V, (x[:, 3:] * p).applyfunc(sp.expand)
    top = sp.Matrix.vstack(squared(V), squared(V) - squared(p), squared(a) - squared(b))
    # Cramer's numerator and denominator are both affine in each rate.
    signs = set()
    bounds = []
    for t, s in product((sp.Rational(49, 100), sp.Rational(51, 100)), repeat=2):
        h = top.col_join(collision(a, t, s) - collision(b, t, s))
        signs.add(sp.sign(h.det()))
        weights = h.inv()[:, 0]
        assert min(weights) > 0
        bounds.append(float(min(weights.multiply_elementwise(squared(V).T))))
    assert len(signs) == 1
    return np.array(p, complex), bounds


def panel(x, arms):
    words = list(arms)
    k = np.stack(list(arms.values()))
    z = k @ x
    cut = np.array([price(w) for w in words])
    compact = np.array([w.rindex("C") - w.index("C") <= 8 for w in words])
    best = compact & (cut == 22)
    assert cut.min() == 14 and cut[compact].min() == 22
    assert best.sum() == 6
    return words, k, z, cut, compact, best


def read(mounted=False):
    raw = (HERE / "branch_readout.json").read_bytes()
    prior = json.loads(raw)
    assert (
        prior["input_sha256"] == sha256((HERE / "escape.json").read_bytes()).hexdigest()
    )
    manifest = e.m.source(mounted)[0]["manifest_sha256"]
    route = e.m.route(12, mounted)
    source = json.loads((HERE / "escape.json").read_bytes())
    assert prior["manifest"] == manifest and all(
        source[k] == v for k, v in route.items()
    )
    data = prior["amplitudes"]
    exact = sp.Matrix(data["real"]) + sp.I * sp.Matrix(data["imag"])
    p, bounds = certificate(exact, prior["amplitude_scale"])
    x = np.array(exact, complex) / prior["amplitude_scale"]
    arms = evolve(prior["patterns"], route["layers"])
    words, k, z, cut, compact, best = panel(x, arms)
    effects = dict(
        split=x, meeting=z, short=z[compact], minimum=z[best], low=z[cut == 14]
    )
    limits = {}
    for label, sl in (("all", slice(6)), ("N", slice(3)), ("P", slice(3, 6))):
        forms = {key: a[:, sl].conj().T @ a[:, sl] for key, a in effects.items()}
        caps = {key: eigvalsh(a)[[0, -1]].tolist() for key, a in forms.items()}
        for key in ("meeting", "short", "minimum", "low"):
            other = "split" if key == "meeting" else "meeting"
            caps[key + "_given_" + other] = eigvalsh(forms[key], forms[other])[
                [0, -1]
            ].tolist()
        limits[label] = caps

    v = np.array(V, complex)

    def norm(a):
        return (abs(a) ** 2).sum(0)

    rows = np.vstack(
        [norm(v), norm(v) - norm(p)]
        + [norm(a[:, :3] @ v) - norm(a[:, 3:] @ p) for a in (x, z)]
    )
    weights = np.linalg.solve(rows, [1, 0, 0, 0])
    assert weights.min() > 0
    np.testing.assert_allclose(z[best, :3] @ v, z[best, 3:] @ p, rtol=0, atol=2e-15)
    # Actual product control and its two preimages, conditional on passing.
    control = k[best, 8]
    fits = {}
    for group, sl in [("N", slice(3)), ("P", slice(3, 6))]:
        u = np.linalg.lstsq(z[best, sl], control, rcond=None)[0]
        np.testing.assert_allclose(z[best, sl] @ u, control, rtol=0, atol=1e-13)
        fits[group] = e.matrices(u / np.linalg.norm(u))
    return dict(
        manifest=manifest,
        **route,
        branch_sha256=sha256(raw).hexdigest(),
        rates=[transfer(1), 1 - transfer(8)],
        minimum_words=[w for w, f in zip(words, best, strict=True) if f],
        trillionths={k: e.tomography(a) for k, a in effects.items()},
        limits=limits,
        input_vectors=dict(N=e.matrices(v), P=e.matrices(p)),
        probability_N=(weights * norm(v)).tolist(),
        probability_P=(weights * norm(p)).tolist(),
        smallest_corner_weights=bounds,
        matched_probabilities={
            key: float(norm(a[:, :3] @ v) @ weights)
            for key, a in effects.items()
            if key in ("split", "meeting", "minimum")
        },
        product_control_fits=fits,
    )


def test_replay_and_rates():
    from ...runner import check
    from ..row_14.test_fragment_shape import certify

    receipt = json.loads(Path(__file__).with_suffix(".json").read_bytes())
    check(read(), receipt)
    b = receipt["trillionths"]
    certify(b["meeting"], 680_000)
    certify(
        [10000 * x - 65 * y for x, y in zip(b["meeting"], b["split"], strict=True)], 0
    )
    for basis in (sp.eye(6)[:, :3], sp.eye(6)[:, 3:]):
        certify(b["minimum"], 23_000, basis)
        certify(
            [250 * x - y for x, y in zip(b["minimum"], b["meeting"], strict=True)],
            0,
            basis,
        )
        certify(b["low"], 40_000, basis)
    for word in receipt["minimum_words"]:
        assert word[0] == word[-1] == "U"
        total = sum(i for i in range(11) if word[i] != "0")
        assert charges(word)[abs(9 * np.arange(12) - total) <= 9].sum() >= 1


def test_dynamics():
    # Check the two half paths against the full colour rotations.
    data, spaces, ids = e.m.sector(12)
    w = data[0]
    _, cost, _, floor = e.setup(data, spaces, ids)
    layers = e.m.route(12, False)["layers"]
    p = json.loads((HERE / "branch_readout.json").read_bytes())
    x = e.decode(p["amplitudes"]) / p["amplitude_scale"]
    start = [a + "00" + b for a, b in product(p["patterns"], repeat=2)]

    def to_word(row):
        return "".join("0CccUL"[i] for i in row)

    assert [to_word(row) for row in w[floor]] == start
    _, w0, v, *_ = next(e.stops(False, "release", (20,)))
    np.testing.assert_array_equal(w, w0)
    swaps, d = e.projection()
    np.testing.assert_allclose(d @ v[floor], x, atol=8e-11, rtol=0)
    v[:] = 0
    v[floor] = d[None, :, None] * x[:, None, :]
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in swaps]
    for layer in layers:
        v *= np.exp(-1j * cost / 108)[:, None, None]
        for k in layer:
            e.m.gate(k, data, turns)(v)
    # No accepted word is left out. The last visit changes only the colours.
    rows = np.flatnonzero((w[:, 5] == 1) & (w[:, 6] == 1))
    actual = v[rows]
    arms = evolve(p["patterns"], layers)
    assert len(arms) == 207
    z = np.stack([arms.get(to_word(w[r]), np.zeros(16)) for r in rows]) @ x
    exp = np.exp(-1j * cost[rows] / 108)[:, None, None]
    expected = exp * (turns[2] @ d)[None, :, None] * z[:, None, :]
    np.testing.assert_allclose(actual, expected, atol=1e-15, rtol=0)
    # Verify the meeting effect on all sixteen input directions.
    k = np.stack(list(arms.values()))
    t, s = transfer(1), 1 - transfer(8)
    u = np.array([[1, 1j], [1j, 1]]) / np.sqrt(2)
    b = np.diag([1, s, t, t * s]).astype(complex)
    b[:2, :2] = u.conj().T @ b[:2, :2] @ u
    np.testing.assert_allclose(
        k.conj().T @ k, t * t * np.kron(np.diag([0, 0, 1, 1]), b), atol=2e-15, rtol=0
    )
    *_, best = panel(x, arms)
    y = k[best]
    np.testing.assert_allclose(y[:, 9], 1j * y[:, 8], atol=1e-15, rtol=0)
    assert not np.delete(y, [8, 9, 12, 13], axis=1).any()
    assert np.linalg.matrix_rank(y, tol=1e-12) == 3


def test_echo():
    from ...research.repair_geometry.colour import products, action

    words, b = products()
    d = b[:, 0]
    perm = action(words, 2, 3)
    u = d[perm]
    assert d @ d == 36 and d @ u == 12
    # Check integer numerators of the two density matrices in units of 1/72.
    x = d + 1j * u
    assert np.array_equal(np.outer(x, x.conj()).real, np.outer(d, d) + np.outer(u, u))
    repeated = np.array([len(set(word[:3])) == 2 for word in words])
    assert u[repeated] @ u[repeated] == 24 and not d[repeated].any()
    for vec, rates in [(d, [0, 1 / 3, 2 / 3, 1 / 3]), (u, [2 / 3, 1 / 3, 0, 1 / 3])]:
        z = vec / 6
        for rate in rates:
            assert abs(np.linalg.norm(z[repeated]) ** 2 - rate) < 1e-14
            z = (z + 1j * z[perm]) / np.sqrt(2)


if __name__ == "__main__":
    e.cli(read, __file__)
