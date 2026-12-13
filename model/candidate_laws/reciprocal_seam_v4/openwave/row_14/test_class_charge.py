"""Bounds from integer means and an independent sharp cut control."""

import json
from pathlib import Path
import numpy as np
import sympy as sp

from ...runner import check
from . import class_charge as m
from .test_fragment_shape import certify

SAVED = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(m.read(), SAVED)


def test_mean_separation():
    unit = SAVED["unit"]
    n, p = sp.eye(6)[:, :3], sp.eye(6)[:, 3:]
    for key, r in SAVED["series"].items():
        t = int(key)
        a = r["banks"]
        if 48 <= t <= 76:
            certify([-x for x in a["score"]], unit * 3 // 1000, n)
            certify(a["score"], unit * 12 // 10000, p)
            for z in [n, p]:
                certify(a["pass_rate"], unit * 17 // 100, z)
        if 52 <= t <= 76:
            certify([-x for x in a["fixed"]], -unit * 14685 // 100000, n)
            certify(a["fixed"], unit * 1507 // 10000, p)
            if t <= 72:
                certify(a["fixed"], unit * 1556 // 10000, p)
        if t in (52, 64):
            for z in (n, p):
                certify(
                    [2 * x - y for x, y in zip(a["old"], a["pass_rate"], strict=True)],
                    0,
                    z,
                )
            charge = [
                200 * x - 37 * y
                for x, y in zip(a["three"], a["pass_rate"], strict=True)
            ]
            certify([-x for x in charge], 0, n)
            certify(charge, 0, p)
        if t in (48, 80):
            assert r["P"]["fixed"][0] < 0.148
        if t in (44, 80):
            assert r["P"]["score"][0] < -0.009
        if t == 56:
            assert r["N"]["three"][1] > r["P"]["three"][0]


def test_sharp_readout_and_confusion():
    (w, _, _, cuts), _, _ = m.i.e.m.sector(12)
    data = m.detectors(w)
    q = cuts[:, 8] - cuts[:, 2]
    np.testing.assert_array_equal(data["fixed"], q / 3)
    assert (
        np.max(abs(q)) == 6 and data["score"].min() == -7 and data["score"].max() == 11
    )
    # Every individual sharp charge report is possible for either launch.
    scores = np.rint(data["score"]).astype(int)
    joint, code = np.unique(100 * scores + q.astype(int), return_inverse=True)
    assert len(joint) == 67
    for t, words, v, *_ in m.i.e.stops(False, "release", range(48, 77, 4)):
        np.testing.assert_array_equal(w, words)
        both = np.zeros((67, 6, 6), complex)
        np.add.at(both, code.ravel(), v.conj().transpose(0, 2, 1) @ v)
        for group in (slice(3), slice(3, 6)):
            assert np.linalg.eigvalsh(both[:, group, group]).min() > 0.000028
        if t not in (52, 64):
            continue
        prob = np.zeros((13, 6, 6), complex)
        np.add.at(prob, q.astype(int) + 6, v.conj().transpose(0, 2, 1) @ v)
        for group in (slice(3), slice(3, 6)):
            assert np.linalg.eigvalsh(prob[:, group, group]).min() > 0.000346
        x = np.einsum("i,ijk->jk", np.arange(-6, 7) / 3, prob)
        saved = SAVED["series"][str(t)]["banks"]["fixed"]
        np.testing.assert_allclose(m.c.f.recover(saved), x, atol=2e-10, rtol=0)
