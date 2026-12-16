"""Validate the released gates, complete source and range-free comparison."""

import json
from itertools import pairwise

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ..threshold_readout import connected_scale
from . import wide_push as w


def test_generator_every_word_and_separate_pulse():
    # Deliberately use non-alternating priorities here.
    for n in (6, 7):
        labels = dict.fromkeys(range(n), 1)
        labels[0], labels[3] = 2, 5
        edges = list(pairwise(range(n)))
        edges[1:4] = edges[1:4][::-1]
        s = Sector(edges, labels, [2 if a < 3 else -2 for a, b in edges])
        ix = [word.index(5) * n + word.index(2) for word in s.words]
        assert len(ix) == n * (n - 1)
        for active in s.layers:
            keys = tuple(edges[k][0] for k in active)
            raw = expm(-1j * s._generator(active))
            u, t = w.gate(n, keys)
            np.testing.assert_allclose(
                t.toarray()[np.ix_(ix, ix)],
                raw * np.exp(1j * 4 * (n - 1) / 108),
                atol=1e-14,
                rtol=0,
            )
            # Contact has only one exchange. An independent tensor product
            # would put nonzero weight on double occupation.
            k = keys[0]
            assert (
                abs(u[k, k] * u[k, k + 1]) > 0.49 and t[k * n + k, k * n + k + 1] == 0
            )


def test_no_source_modes_removed():
    idx, g = w.solo.d.source(1 / 80, ((0, 1),))
    complete = w.solo.packet(idx, g, 360)
    x = w.incoming()
    assert x.shape == (404, 23)
    np.testing.assert_allclose(
        x @ x.conj().T, complete @ complete.conj().T, atol=2e-15, rtol=0
    )
    receipt = json.loads(w.OUT.read_text())
    np.testing.assert_allclose(
        w.solo.signs(idx, g), receipt["moments"], atol=1e-8, rtol=0
    )
    np.testing.assert_allclose(
        w.solo.measure(complete)["scores"],
        receipt["input"]["scores"],
        atol=1e-13,
        rtol=0,
    )


def test_independent_terminal_measurement():
    # Transposed conventions. The independent solver moves one matrix per
    # component by indexing rows and columns, with no sparse joint gate.
    d = 34
    v, y = w.prepare(d)
    n = len(v)
    B = np.linalg.norm(y) ** 2
    occ = np.zeros(n)
    layers, prefix = w.calendar()
    for x in y.T:
        z = x.reshape(n, n).T.copy()
        for layer in reversed(prefix):
            connected_scale.layer(z, layer, True)
        assert np.linalg.norm(np.tril(z)) < 1e-15
        for _ in range(w.STOP):
            for layer in layers:
                connected_scale.layer(z, layer)
        occ += (abs(z) ** 2).sum(axis=0)

    def solo(bonds, inv=False):
        h = (1 - 1j if inv else 1 + 1j) / 2
        i = np.array(bonds)
        diff = h * (v[i] - v[i + 1])
        v[i] -= diff
        v[i + 1] += diff

    for layer in reversed(prefix):
        solo(layer, True)
    for _ in range(w.STOP):
        for layer in layers:
            solo(layer)
    old = json.loads(w.OUT.read_text())["trials"][2]
    assert old["phase"] == 1 and old["cells"] == d
    for key, target in (
        ("blank", abs(v) ** 2),
        ("live", (occ + abs(v) ** 2) / (1 + B)),
    ):
        np.testing.assert_allclose(target, old["end"][key], rtol=0, atol=2e-14)
    # A closer centre would couple the tips during apparatus preparation.
    v, y = w.aligned(w.prepare(16), True)
    assert np.linalg.norm(np.triu(y.T.reshape(-1, n, n))) > 1e-10


def test_six_terminal_laws_and_both_clocks():
    saved = json.loads(w.OUT.read_text())
    # Replay on the assembled 200-holder guide, including the control
    # preparation. Cross-check the unaligned sweep and the end analysis.
    new = w.report()
    assert saved["manifest"] == new["manifest"] == w.step.PIN
    assert saved["archive"] == new["archive"] == w.step.DIGEST
    assert saved["prefix"] == new["prefix"] == 11
    assert saved["holder_pair"] == new["holder_pair"] == [1512, 1524]
    for old, r in zip(saved["trials"], new["trials"], strict=True):
        assert old["cells"] == r["cells"] and old["phase"] == r["phase"]
        for mode in ("raw", "aligned"):
            np.testing.assert_allclose(r[mode], old[mode], rtol=0, atol=1e-12)
        for trial in (old, r):
            end = trial["end"]
            assert trial["first_sweep_bounds"][0] < trial["first_sweep_bounds"][1]
            np.testing.assert_allclose(trial["raw"][:2], 0, atol=2e-14, rtol=0)
            for kind in ("live", "blank"):
                assert abs(sum(end[kind]) - 1) < 1e-12 and min(end[kind]) >= -1e-15
                np.testing.assert_allclose(
                    end[kind], old["end"][kind], rtol=0, atol=1e-13
                )
            # Sum from the other end. A ruler assigning even one per cent
            # here retains the sign after a uniform 1e-6 tail error.
            a = -np.cumsum(np.subtract(end["live"], end["blank"]))[:-1]
            assert abs(a.sum() - trial["raw"][-1]) < 1e-11
            assert min(a) > -1e-12 and min(a[64:81]) > 0.00013
            assert 0.01 * min(a[64:81]) + min(0, min(a)) > 1e-6
            assert abs(a[66] - end["at_66"]) < 1e-13
    for db in (saved, new):
        for c in db["checks"]:
            assert c["minimum_spread"] > 0.008
            assert c["maximum_error_for_spread"] > 1e-6
            if c["mode"] == "raw":
                assert c["inward_at_all"] == [41]
                assert max(c["at_41"]) < 0 < c["two_sweep_41"][2]
            else:
                assert c["inward_at_all"] == [] and min(c["at_41"]) > 0
