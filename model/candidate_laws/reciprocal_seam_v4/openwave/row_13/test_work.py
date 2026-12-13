"""Cross-check the price changes, rank assumptions and ordered exchanges."""

from pathlib import Path
import json

import numpy as np
import pytest

from ...runner import check
from . import work as w

SAVED = json.loads(Path(w.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(w.read(), SAVED)


def test_shortcuts():
    mat = np.array(SAVED["changes_times_1e10"], dtype=np.int64)
    w.certify(mat)
    for fail in (mat[:36].copy(), mat.copy(), np.zeros_like(mat)):
        fail[:, 0] = fail[:, 1]
        with pytest.raises(ValueError):
            w.certify(fail)
    # Only sharp source columns lack the required interference information.
    assert np.linalg.matrix_rank(mat[list(range(6)) + list(range(36, 42))]) <= 12
    np.testing.assert_allclose(
        mat[:36, :11].sum(1) / w.PREC,
        SAVED["stops"][0]["electric_gain"]["means"],
        atol=1e-9,
        rtol=0,
    )
    for i, s in enumerate(SAVED["stops"]):
        b = mat[36 * i : 36 * (i + 1)] / w.PREC
        loss = -b[:, :11].sum(1) - b[:, [11, 15, 19]].sum(1)
        np.testing.assert_allclose(loss, s["net_loss"]["means"], atol=1e-9, rtol=0)
        for k in ("electric_gain", "net_loss", "final_switch_gain"):
            item = s[k]
            means = np.array(item["means"])
            with pytest.raises(ValueError):
                w.margins(means, int(np.ceil(1000 * item["extremes"][0])) + 1)


def test_exchange_and_interference():
    # Arbitrary coherent input on the complete sharp-word sector.
    data, _, _ = w.e.m.sector(12)
    words = data[0]
    rng = np.random.default_rng(1403)
    v = rng.normal(size=(len(words), 5, 1)) + 1j * rng.normal(size=(len(words), 5, 1))
    v /= np.linalg.norm(v)
    s = w.e.projection()[0]

    def trans(k, x):
        return w.swap(words, x, k, s)

    a, b = trans(4, v), trans(5, v)
    np.testing.assert_allclose(trans(4, a), v, atol=1e-14, rtol=0)
    z = trans(5, a)
    np.testing.assert_allclose(trans(4, z), trans(5, trans(4, b)), atol=1e-14, rtol=0)
    # Compare plus and minus arm weights with each quadrature separately.
    p = np.vdot(b, a)
    for phase in (1, 1j):
        diff = (
            np.linalg.norm(v + phase * z) ** 2 - np.linalg.norm(v - phase * z) ** 2
        ) / 4
        assert abs(diff - (phase * p).real) < 1e-12
    np.testing.assert_allclose(
        np.linalg.norm(v - a) ** 2 / 4, (1 - np.vdot(v, a).real) / 2, atol=1e-14, rtol=0
    )


def test_locally_identical_launches():
    """Diagonal electric functions can dress a three-site term without helping."""
    record = json.loads(Path(w.e.__file__).with_suffix(".json").read_bytes())
    block = w.e.decode(record["release"][0]["return_block"])
    sectors = [[w.e.m.word(layout, p, 0) for layout in w.e.m.LAYOUTS] for p in range(2)]
    assert (
        min(
            sum(a != b for a, b in zip(u, v, strict=True))
            for u in sectors[0]
            for v in sectors[1]
        )
        == 4
    )
    assert abs(abs(block[0, 3]) - abs(block[3, 0])) > 0.000270
    for sign, prob in [(1, 0.511822161915), (-1, 0.513955011541)]:
        x = np.zeros(6)
        x[[0, 3]] = np.array([1, sign]) / np.sqrt(2)
        assert abs((1 + abs(x @ block @ x) ** 2) / 2 - prob) < 1e-11
