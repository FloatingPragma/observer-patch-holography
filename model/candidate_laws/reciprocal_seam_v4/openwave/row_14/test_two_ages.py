"""Joint tag and shape checks independent of the supplied SVD basis."""

import json
from pathlib import Path

import numpy as np
import sympy as sp

from ...runner import check
from . import two_ages as m
from .test_fragment_shape import certify

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_replay(monkeypatch):
    original = m.detector

    def compare(rows, line, opposing):
        r, s = original(rows, line, opposing)
        # Span the same forbidden space using column-normalized inputs
        # in a different order. Compare the effects, not the two ray labels.
        b = np.zeros((len(rows), 10, 8), complex)
        b[:, :5, 0] = line[rows[:, 0]]
        b[:, 5:, 1] = line[rows[:, 1]]
        b[:, :, 2:] = opposing[rows].reshape(-1, 10, 6)[:, :, ::-1]
        q = np.linalg.qr(b / np.linalg.norm(b, axis=1)[:, None, :], mode="complete")[0][
            :, :, 8:
        ]
        np.testing.assert_allclose(
            q @ q.conj().transpose(0, 2, 1),
            r.conj().transpose(0, 2, 1) @ r,
            atol=1e-10,
            rtol=0,
        )
        return r, s

    monkeypatch.setattr(m, "detector", compare)
    check(m.read(), DATA)


def test_sites_and_null():
    data = m.e.m.sector(12)[0]
    w, _, _, cuts = data
    for side in (0, 1):
        rows = m.layouts(data, side)
        assert len(np.unique(rows)) == 5040
        i, j = rows.T
        np.testing.assert_array_equal(cuts[i, :10], cuts[j, :10])
        assert (abs(cuts[i, 10] - cuts[j, 10]) == 3 * side).all()
        last, bands, triples = m.c.geometry(w)
        assert (last[rows] == 4 + side).all()
        g, tag = m.scores(w[i])
        assert np.array_equal(tag, triples[j])
        for r in (1, 2, 3, 4):
            np.testing.assert_allclose(
                g[f"enclosed{r}"], bands[:r, j].sum(0) / 3, atol=1e-14
            )
        if not side:
            # Uniformly permuting the charges on the eight nonzero sites
            # preserves all four centres and cancels the signed readings.
            labels = w[i, :10]
            _, layout = np.unique(
                (labels != 0).astype(int) + (labels == 4), axis=0, return_inverse=True
            )
            for key, x in g.items():
                if key != "pass_rate":
                    assert max(abs(np.bincount(layout.ravel(), x))) < 1e-10


def test_identification():
    n = sp.eye(3).col_join(sp.zeros(3))
    p = sp.zeros(3).col_join(sp.eye(3))
    for side, good, other, rate, triples in (
        ("N", n, p, 77_000_000, 17_800_000),
        ("P", p, n, 117_200_000, 35_000_000),
    ):
        obs = DATA["tags"][side]
        assert obs["single_min"] > 0.000036 and obs["paired_min"] > 0.00016
        assert obs["encounter"]["acted"] < 1e-24 and obs["encounter"]["omitted"] > 0.03
        assert obs["fragment"][2] > 0.00059 and obs["fragment"][3] > 0.0046
        for x in obs["train"].values():
            certify(x["full"]["pass_rate"], rate, good)
            certify(x["triples"]["pass_rate"], triples, good)
            certify([-v for v in x["full"]["pass_rate"]], -1, other)
            certify(x["copied"], 37_700_000, other)
        for x in obs["held"].values():
            certify(x, 64_100_000, other)


def test_profile():
    n = sp.eye(3).col_join(sp.zeros(3))
    for x in DATA["tags"]["N"]["train"].values():
        for reader in ("full", "unfiltered"):
            g = x[reader]
            for metric in ("mean", "median", "midpoint", "charged"):
                certify([-v for v in g[metric]], 190_000_000, n)
            for r in (1, 2, 3, 4):
                certify(g[f"enclosed{r}"], 6_000_000, n)
            certify(g["cosine"], 17_200_000, n)
        y = x["triples"]
        for metric in ("mean", "median", "midpoint"):
            certify([-v for v in y[metric]], 2_700_000, n)
        certify(y["charged"], 8_600_000, n)
        certify(y["cosine"], 210_000, n)
        lo, _, hi = np.linalg.eigvalsh(m.f.recover(y["enclosed1"])[:3, :3])
        assert lo < 0 < hi
