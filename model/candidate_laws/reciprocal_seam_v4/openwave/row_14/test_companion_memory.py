"""Frequency bounds, independent address check and a common-input ambiguity."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from . import companion_memory as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_replay():
    m.VERIFY(m.read(), DATA)
    prior = Path(m.c.__file__).with_suffix(".json").read_bytes()
    assert DATA["anchor_sha256"] == sha256(prior).hexdigest()
    assert DATA["holders"] == [1557806850, 1557806862]
    source = json.loads(prior)["trials"]
    for key, old in (("hidden", "first"), ("pooled", "pooled")):
        for k, answer in enumerate(("N", "P")):
            assert (
                abs(
                    DATA["release"][key][k] / DATA["unit"]
                    - source[old][answer]["released"]
                )
                < 1e-11
            )


def test_one_bit():
    assert DATA["unit"] == 10**12
    assert DATA["stops"] == [0, *range(3, 121, 4)]
    assert DATA["columns"] == ["N", "P"]
    idx = np.searchsorted(DATA["stops"], np.arange(121), side="right") - 1
    gap = {}
    for name, v in DATA["joint"].items():
        r = np.array(DATA["release"][name])
        x = np.array(v)
        assert min(r) > 5.69e6 and np.all((0 <= x) & (x <= r))
        n, p = (x[idx] / r).T
        gap[name] = p - n
        if name == "hidden":
            assert n[55:81].max() < 0.7375 and p[55:81].min() > 0.7438
    # Allow 1e-10 per raw probability including the denominator.
    assert 2e-10 / (5.69e-6 - 1e-10) < 0.000036
    eps = 2 * 0.000036
    assert min(DATA["release"]["hidden"]) > 29e6
    assert 2e-10 / (29e-6 - 1e-10) < 7e-6
    assert gap["hidden"][:87].min() > 0.0116 + 14e-6
    assert gap["hidden"][87] < -0.005 - eps
    assert min(DATA["release"]["recorded"]) > 17e6
    assert 2e-10 / (17e-6 - 1e-10) < 12e-6
    assert gap["recorded"][:81].min() > 0.004 + 24e-6
    assert gap["outer"][:87].min() > 0.043 + eps
    assert gap["outer"][87:95].min() > 0.015 + eps
    assert gap["outer"][95] < -0.023 - eps
    assert gap["inner"][52] < -0.014 - eps
    assert gap["pooled"][80] < -0.018 - eps
    assert not gap["reset"].any()
    for k in ("joint", "release"):
        x = {key: np.array(rows) for key, rows in DATA[k].items()}
        assert abs(x["recorded"] - x["inner"] - x["outer"]).max() <= 1
        assert abs(x["hidden"][..., 0] - 4 * x["outer"][..., 0]).max() <= 3


def test_arbitrary_input():
    assert DATA["probe_unit"] == m.p.UNIT == 10**9
    # Scale by ten solely to use the integer checker at 1e-7 per frequency.
    for rows in DATA["probes"].values():
        for row in rows:
            m.p.verify(10 * np.array(row), False, 5)
    data, launch = m.p.layout()
    a = m.p.prepare(data, launch)[0]
    g = m.effects(data, a)
    # Rebuild the outer-address answer from occupied ranks and colour signs.
    w = m.p.e.m.sector(12)[0][0]
    seats = w[w != 0].reshape(-1, 10)[:, :9].reshape(-1, 3, 3)
    valid = ((seats == 1).sum(2) == 2).all(1) & (w[:, 10] == 0)
    swaps, _ = m.p.e.projection()
    even = np.eye(5)
    for j in (0, 2, 4):
        even = even @ (np.eye(5) + swaps[j]) / 2
    for side in (0, 1):
        mask = valid & (w[:, 11] == 4 + side) & (seats[:, 0] == 4 + side).any(1)
        assert mask.sum() == 270
        ix = data[2].searchsorted(np.where(w[mask] == 4, 0, w[mask]) @ data[1])
        x = (even @ a.reshape(-1, 5, 6)[ix]).reshape(-1, 6)
        np.testing.assert_allclose(
            x.conj().T @ x / 6, g["outer"][side], atol=1e-13, rtol=0
        )
    for n, p in g.values():
        _, v = eigh(n, p)
        left, right = n @ v, p @ v
        np.testing.assert_allclose(
            left / np.linalg.norm(left, axis=0),
            right / np.linalg.norm(right, axis=0),
            atol=1e-10,
            rtol=0,
        )
    # Also hide the early charge after the companion address was recorded.
    # Iterate a positive map to exhibit one common prior. Existence in general
    # follows from a fixed point and does not assume convergence of iteration.
    e, left = g["inner"]
    _, right = g["outer"]
    u, v = np.linalg.solve(e, left), np.linalg.solve(e, right)
    rho = np.eye(6) / 6
    for _ in range(32):
        rho = u @ rho @ u.conj().T + v @ rho @ v.conj().T
        rho /= np.trace(rho)
    n = 2 * e @ rho @ e
    p = left @ rho @ left + right @ rho @ right
    assert min(np.trace(n).real, np.trace(p).real) > 1e-9
    assert np.linalg.norm(n / np.trace(n) - p / np.trace(p)) < 1e-9
