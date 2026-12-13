"""All layout transitions, including the colour action left unmeasured by a mark."""

import json
from pathlib import Path

import numpy as np
from scipy.sparse import eye

from . import marked_charge as a


def receipt(mod):
    return json.loads(Path(mod.__file__).with_suffix(".json").read_text())


def test_native_blocks():
    for name in ("N", "P"):
        data, _ = a.launch(name)
        guide = a.m.Positive(data)
        for links in a.s.LAYERS:
            law = eye(2520, format="csr")
            for k in links:
                ix, hop = a.kernel(data, k)
                law = law.multiply(1 - hop) + law[ix].multiply(hop)
                law = law.tocsr()
            blocks = guide.layer(links).tobsr(blocksize=(5, 5))
            blocks.eliminate_zeros()
            out = np.repeat(np.arange(2520), np.diff(blocks.indptr))
            rates = np.asarray(law[out, blocks.indices]).ravel()
            assert len(rates) == law.nnz and min(rates) > 0
            gram = blocks.data.conj().transpose(0, 2, 1) @ blocks.data
            assert np.max(abs(gram - rates[:, None, None] * np.eye(5))) < 1e-11
            assert np.max(abs(law.sum(0) - 1)) < 1e-12
            assert np.max(abs(law.sum(1) - 1)) < 1e-12


def test_replay():
    d, ref = receipt(a), receipt(a.m)
    a.verify(a.read(), d)
    for key in (
        "companion",
        "holders",
        "manifest",
        "path_sha256",
        "layers",
        "priorities",
    ):
        assert d[key] == ref[key]
    for name in ("N", "P"):
        rows = d[name]["records"]
        assert [r["count"] for r in rows] == list(a.STOPS)
        for t in (0, 1):
            np.testing.assert_allclose(
                rows[t]["shells"], ref[name][t]["shells"], rtol=0, atol=1
            )


def above(row, floor, error=100_000):
    """Integers in billionths. Positive minors for every two-line mixture."""
    u, v, x, y = map(int, row)
    b = floor + error
    assert u > b
    assert 4 * (u - b) * (v - b) > (2 * x - u - v) ** 2 + (2 * y - u - v) ** 2


def test_comparison():
    d, ref = receipt(a), receipt(a.m)
    for name in ("N", "P"):
        n = int(name == "P")
        r = {t["count"]: np.array(t["shells"]) for t in d[name]["records"]}
        unmarked = np.array(ref[name][4]["shells"])
        above(unmarked[5] - r[4][5], 9_000_000, 200_000)
        uniform = np.array(d[name]["uniform"])
        np.testing.assert_array_equal(
            uniform,
            n
            * np.array(
                [111111111, 200000000, 200000000, 200000000, 200000000, 88888889]
            ),
        )
        for row, mean in zip(r[400], uniform, strict=True):
            above(row, int(mean) - 110_000, 100_001)
            above(-row, -int(mean) - 110_000, 100_001)
        for m in r.values():
            assert max(abs(m.sum(0) - n * 10**9)) <= 3
        if name == "N":
            above(-r[4][0], -54_000_000)
            above(r[4][2], -197_000_000)
            above(-r[40][0], 500_000)
            above(r[40][2], -3_300_000)
            above(unmarked[0], 81_000_000)
            above(-unmarked[2], 291_000_000)
        else:
            above(r[40][2], 194_000_000)
            above(-unmarked[2], -171_000_000)
