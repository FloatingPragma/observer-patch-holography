"""Independent full-guide work identities and withheld phase prediction."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import switch_pair as s


def test_frequencies():
    d = json.loads(Path(s.__file__).with_suffix(".json").read_bytes())
    s.verify(s.read(), d)
    n = d["unit"]
    assert n == 10**9 and len(d["shots"]) == 7
    for item in d["shots"]:
        x, y = np.array(d["inner"])[np.array(item["lines"]) // 2] / n
        code = item["twice_cosine"]
        a, odd, t, cost, work = s.predict(x, y, code / 2)
        np.testing.assert_allclose(
            [item["one"], item["odd"], item["transfer"]],
            n * np.array([a, odd, t]),
            atol=3,
            rtol=0,
        )
        start, stop = (np.array(item[k]) / n for k in ("launch", "joined"))
        assert item["launch"] == item["isolated"]
        assert abs(stop[-1] - start[-1] - work) < 2e-9
        assert abs(item["odd"] / n * np.pi / 2 - cost) < 3e-9
        for rates in (start, stop):
            assert (
                abs(rates[:5].sum() / 12 + rates[5:7].sum() * np.pi / 2 - rates[-1])
                < 3e-9
            )
    held = d["shots"][-1]
    assert held["lines"] == [1, 5] and held["twice_cosine"] == 1
    assert d["shots"][1]["transfer"] - d["shots"][0]["transfer"] > 293_000_000


def test_intertwining():
    g, half, v, _ = s.j.setup()
    _, _, steps, wait, cols = s.j.controls(g, half, v)
    active = g._generator(g.layers[0])
    middle = np.diag(np.asarray(g.fluxes)[:, -1] ** 2 / 108)
    t = 12 * middle
    assert np.array_equal(t, t @ t)
    r = steps[2] @ wait.conj().T
    assert np.linalg.norm(active @ t - t @ active) < 1e-12
    h = active - middle
    assert np.linalg.norm(h @ r - r @ h) < 1e-12
    # All isolated inputs, including coherence between unmatched lines.
    for f in (1, 4):
        y = expm(1j * f * h)
        assert (
            np.linalg.norm(
                y @ steps[2] @ v
                - steps[2] @ wait.conj().T @ expm(1j * f * active) @ wait @ v
            )
            < 1e-11
        )
    inner = np.diag((np.array(half.words)[:, 1] == 5).astype(float))
    parity = np.eye(6)[
        [half.words.index(tuple(4 - z if z != 5 else 5 for z in w)) for w in half.words]
    ]
    assert np.linalg.matrix_rank(inner @ (np.eye(6) - parity)) == 1
    odd = cols[:, [1, 3, 5]]
    assert np.linalg.norm(parity @ odd + odd) < 1e-12
    assert np.linalg.norm(odd.conj().T @ odd - np.eye(3)) < 1e-12
    overlap = odd.conj().T @ inner @ odd
    p = overlap.diagonal().real
    np.testing.assert_allclose(abs(overlap) ** 2, np.outer(p, p), atol=1e-13, rtol=0)
