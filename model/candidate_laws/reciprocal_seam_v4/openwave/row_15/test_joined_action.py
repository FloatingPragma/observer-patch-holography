"""Independent endpoint and preparation checks on the continued six-holder action."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm, schur

from . import joined_action as a

HERE = Path(__file__).parent
DATA = json.loads((HERE / "joined_action.json").read_bytes())


def test_guide():
    assert a.read() == DATA
    assert (
        sha256((HERE / "local_join.json").read_bytes()).hexdigest()
        == DATA["local_join_sha256"]
    )
    assert DATA["scales"] == [4831, 21]
    assert DATA["delays"] == [[1], [1, 64, 2048]]
    p, q, lo, hi = DATA["shots"]
    assert p["joined_yes"] == q["joined_yes"]
    assert lo["difference"] < -4.64 and hi["difference"] > 2.47
    assert q["bridge_yes"][1] - p["bridge_yes"][1] > 0.00093
    for r in DATA["shots"]:
        diff = r["difference"]
        assert abs(diff - 8 * (r["joined_yes"] - r["isolated_yes"])) < 2e-8
        for rate, scale in zip(r["bridge_yes"], DATA["scales"], strict=True):
            assert abs(diff - 4 * scale * (rate - 0.5)) < 1.1e-6


def test_endpoint():
    # Instead of continuing the ordered factors, calibrate at the native
    # endpoint by checking every sector trace on an independent Schur basis.
    s, r, v, words = a.j.setup()
    k, _, steps, wait, _ = a.j.controls(s, r, v)
    u = steps[2] @ steps[1] @ steps[0]
    h = sum(s._generator(layer) for layer in s.layers)
    assert [s["turns"] for s in DATA["sectors"].values()] == [1, 3, 1, 2, 0, 0]
    price = np.zeros_like(u)
    for key, basis, _ in a.sectors(s):
        section = DATA["sectors"][str(key)]
        lines = np.array(section["lines"])
        assert np.ptp(lines) < 2 * np.pi
        assert abs(sum(lines) - np.trace(basis.T @ h @ basis)) < 1e-7
        z, columns = schur(basis.T @ u @ basis, output="complex")
        matches = abs(np.diag(z)[:, None] - np.exp(-1j * lines)) < 1e-8
        assert (matches.sum(0) == 1).all() and (matches.sum(1) == 1).all()
        x = basis @ columns
        price += (x * (matches @ lines)) @ x.conj().T
    assert np.linalg.norm(expm(-1j * price) - u, 2) < 1e-8
    assert 0.51954 < np.linalg.eigvalsh(price).min() < 0.51955
    assert 0.41329 < np.linalg.eigvalsh(k).min() < 0.41330
    assert np.linalg.norm(expm(-1j * k) - v.T @ wait @ steps[1] @ steps[0] @ v) < 1e-10
    other = json.loads((HERE / "bridge_response.json").read_bytes())
    raw = json.loads((HERE / "local_join.json").read_bytes())
    for label, shot in zip(("plus", "minus"), DATA["shots"][:2], strict=True):
        # The same long-time statistics also allow a different mean when
        # the continued prices are replaced by one turn for the entire guide.
        p = np.array(raw[label]["stationary"]) / raw["unit"]
        q = np.array(other["joined_angles"]) / other["unit"]
        assert 8 * shot["joined_yes"] - p @ q > 0.02
        assert (
            abs(
                p @ q
                - 8 * shot["isolated_yes"]
                - 4
                * other["scale"]
                * (other[label]["constructive"] / other["unit"] - 0.5)
            )
            < 6e-6
        )
