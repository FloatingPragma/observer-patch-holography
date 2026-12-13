"""Local algebra and explicit priority replay for the stationary pair gap."""

import json
from pathlib import Path
import numpy as np
import sympy as sp

from ...runner import check
from . import gap_mass as g


def test_prices():
    data = json.loads(Path(g.__file__).with_suffix(".json").read_bytes())
    check(g.read(), data)
    for record in data["stationary"]["records"]:
        target = ((7 - 24j) / 25) ** record["sweeps"]
        assert abs(complex(*record["ratios"][0]) - target) < 1e-13
        assert abs(record["gaps"][1] - 1 / 19) < 1e-13
    for r in data["moving_pair"]:
        row = r["records"][1]
        assert (
            abs(
                complex(*row["ratios"][0]) / complex(*row["ratios"][1])
                - np.exp(-1j * r["k"])
            )
            < 1e-12
        )
    # The unused pi/2 reference setting is dark on the odd detector.
    ref, _ = g.prepare(g.pi / 2, True)
    assert abs(ref[g.position(19)]) < 1e-14


def test_fibre():
    """Keep enough vacant tail to include every output of the tested stencils."""
    z = sp.Symbol("z", nonzero=True)
    size = 32

    def layer(parity):
        out = sp.zeros(size)
        for j in range(size):
            d, p = j // 2 + 1, j % 2
            if d == 1 and p == parity:
                out[j, j] = 1
                continue
            rates = ((1 - sp.I) / 2, (1 + sp.I) / 2)
            for left, a in enumerate(rates):
                for right, b in enumerate(rates):
                    i = p + (left if p == parity else -left)
                    k = p + d + (right if (p + d) % 2 == parity else -right)
                    target = 2 * (k - i - 1) + i % 2
                    if target < size:
                        out[target, j] += a * b * z ** (-(i // 2))
        return out.applyfunc(sp.expand)

    a, b = layer(0), layer(1)
    f = (b * a).applyfunc(sp.expand)
    zero = f.subs(z, 1)
    deriv = sp.I * f.diff(z).subs(z, 1)
    d, w = [], []
    for r in range(1, 6):
        i = 4 * r - 2
        v = sp.eye(size)[:, i] - sp.eye(size)[:, i + 1]
        h = sp.zeros(size, 1)
        h[i : i + 6, 0] = sp.Matrix([-1, -1, -2 * sp.I, 2 * sp.I, 1, 1])
        d.append(v)
        w.append(h)
        assert zero * v == -v and zero * h == -h
        assert (f * v)[i - 2 : i + 4, 0] == sp.Matrix(
            [
                sp.I * (1 / z - 1) / 2,
                0,
                -(1 + 1 / z) / 2,
                (1 + z) / 2,
                0,
                sp.I * (1 - z) / 2,
            ]
        ).applyfunc(sp.expand)
    for j, x in enumerate(d):
        for k, y in enumerate(w):
            assert (x.H * deriv * d[k])[0] == 0
            assert (y.H * deriv * x)[0] == 2 * sp.I * (int(j == k + 1) - int(j == k))
    # All vectors supported on gaps 1..10. Allow the output to leave this set.
    assert 20 - (zero + sp.eye(size))[:, :20].rank() == 9


def test_native_counts():
    """Forward propagation through inverse alignment, true visits and readout."""
    path = json.loads((g.guide.HERE / "guide.json").read_text())
    priority = path["priorities"]
    prefix, parity = g.inertia.align(priority)
    assert not parity and len(prefix) == 40
    layers = [[] for _ in range(7)]
    t = [0] * (len(priority) + 1)
    for j in sorted(range(len(priority)), key=priority.__getitem__):
        level = max(t[j], t[j + 1])
        t[j] = t[j + 1] = level + 1
        layers[level].append(j)
    n = 320
    off = g.START - 140
    i, j = np.triu_indices(n, 1)

    def run(v, visits, scale):
        for links in visits:
            active = np.zeros(len(priority) + 1, bool)
            active[links] = True
            for pos, free, inc in ((i, i + 1 < j, 1), (j, j + 1 < n, j)):
                use = free & active[pos + off]
                left = i[use] + j[use] * (j[use] - 1) // 2
                right = left + (inc if isinstance(inc, int) else inc[use])
                d = scale * (v[left] - v[right])
                v[left] -= d
                v[right] += d

    saved = json.loads(Path(g.__file__).with_suffix(".json").read_bytes())
    a, b = np.array(g.WORDS).T + 140
    inds = a + b * (b - 1) // 2
    source = np.zeros((n * (n - 1) // 2, 6), complex)
    for index, (key, flag) in enumerate(
        (("stationary", False), ("moving_pair", False), ("moving_reference", True))
    ):
        data = saved[key] if index == 0 else saved[key][-1]
        source[inds, 2 * index : 2 * index + 2] = np.column_stack(
            g.prepare(data["k"], flag)
        )
    run(source, reversed(prefix), (1 - 1j) / 2)
    for count in range(1, 9):
        run(source, layers, (1 + 1j) / 2)
        if count not in (1, 8):
            continue
        v = source.copy()
        run(v, prefix, (1 + 1j) / 2)
        for index, key in enumerate(("stationary", "moving_pair", "moving_reference")):
            data = saved[key] if index == 0 else saved[key][-1]
            row = data["records"][1 if count == 1 else -1]
            for k, x in enumerate((18, 19, 20)):
                ref, pair = v[inds[g.position(x)], 2 * index : 2 * index + 2]
                probs = abs(ref + g.Z * pair) ** 2 / data["norms"]
                np.testing.assert_allclose(
                    probs, row["probabilities"][k], atol=2e-14, rtol=0
                )
