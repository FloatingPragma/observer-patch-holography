"""Integer positivity checks and an independent two-component submatrix."""

from hashlib import sha256
import json

import numpy as np
import pytest

from . import rays


def exceeds(panel, num, den):
    """Sylvester's criterion on the realification of F−(num/den)I."""
    A = np.asarray(panel["real"], dtype=object)
    B = np.asarray(panel["imag"], dtype=object)
    matrix = den * np.block([[A, -B], [B, A]]) - num * panel[
        "n"
    ] * rays.SCALE**2 * np.eye(10, dtype=int).astype(object)
    assert np.array_equal(matrix, matrix.T)
    prev = 1
    while matrix.size:
        pivot = matrix[0, 0]
        if pivot <= 0:
            return False
        nxt = pivot * matrix[1:, 1:] - matrix[1:, :1] * matrix[:1, 1:]
        assert not (nxt % prev).any()
        matrix = nxt // prev
        prev = pivot
    return True


def test_unvarying_ray_fails():
    panel = rays.frame(np.tile(rays.PLUS, (27, 1)))
    np.testing.assert_allclose(panel["eigenvalues"], [0, 0, 0, 0, 1], atol=1e-14)
    assert not exceeds(panel, 0, 1)
    assert not exceeds(panel, 1, 1000)


def test_pullback_order():
    rng = np.random.default_rng(511)
    shape = (4, 2, 5, 5)
    ops = np.linalg.qr(rng.normal(size=shape) + 1j * rng.normal(size=shape))[0]
    d = dict(t=np.array([4]), first=np.array([2]), i=np.array([0]), j=np.array([1]))
    row = rays.pullback(d, ops)[0]
    forward = np.eye(5)
    for t, site in ((1, 0), (2, 0), (3, 1)):
        forward = ops[t, site] @ rays.pairs.law.STEP @ forward
    np.testing.assert_allclose(row, rays.TEST[1].conj() @ forward, atol=1e-13)


@pytest.mark.parametrize("seed", rays.ROOTS)
def test_effects(seed):
    book = json.loads((rays.HERE / "rays.json").read_bytes())
    assert book["scale"] == rays.SCALE == 2**36
    assert book["plan"] == sha256((rays.HERE / "RAYS_PLAN.md").read_bytes()).hexdigest()
    pin = (rays.clock.HERE / "records.json").read_bytes()
    assert book["records"] == sha256(pin).hexdigest()
    item = book["histories"][seed]
    assert item["manifest"] == json.loads(pin)["histories"][seed]["manifest"]
    assert max(item["max_errors"]) < 1e-10
    d = rays.clock.load(seed)
    for name, q in (("single", 0), ("positive", 1), ("negative", -1)):
        panel = item[name]
        use = d["q"] == q
        assert panel["n"] == int(use.sum())
        assert panel["plus"] == int((d["sign"][use] > 0).sum())
        gram = (
            np.array(panel["real"], float) + 1j * np.array(panel["imag"], float)
        ) / (rays.SCALE**2 * panel["n"])
        np.testing.assert_allclose(
            np.linalg.eigvalsh(gram), panel["eigenvalues"], rtol=0, atol=1e-10
        )
        for sub in (gram[:3, :3], gram[3:, 3:]):
            assert np.trace(sub) == pytest.approx(0.5, abs=1e-10)
        cols = np.column_stack((d["u"][use, 0], d["v"][use, 0])) * np.sqrt(2)
        expected = cols.conj().T @ cols / len(cols)
        np.testing.assert_allclose(
            gram[np.ix_([0, 3], [0, 3])], expected, rtol=0, atol=1e-10
        )
        assert (rays.PLUS.conj() @ gram @ rays.PLUS) == pytest.approx(
            d["p"][use, 0].mean(), abs=1e-10
        )
        assert exceeds(panel, 1, 1000)
        assert exceeds(panel, 61494, 10**6)  # tighter summary after inspection
        micro = round(panel["eigenvalues"][0] * 10**6)
        assert exceeds(panel, micro - 1, 10**6)
        assert not exceeds(panel, micro + 1, 10**6)
