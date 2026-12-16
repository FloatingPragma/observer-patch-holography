"""Transfer through actual registered contacts and two independent field readers."""

import json

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import Sector
from . import screen_return as s


def replay(H, start, alphabet, mark):
    # Full fixed-inventory generator including the side sites and every wait.
    size, pad = s.field.geometry(H)
    i = pad + start
    r, t = size, size + 1
    edges = [(k, k + 1) for k in range(size - 1)] + [(i, r), (r, t)]
    blank, signal = alphabet
    labels = dict.fromkeys(range(size + 2), blank)
    labels[i] = signal
    # The splitter has three active neighbours. Carry its charge outwards
    # on the spoke; all other required exterior compensations have free ports.
    q = int(blank == 1)
    sector = Sector(edges, labels, [0] * (size - 1) + [q, q])
    assert len(sector.words) == size + 2
    assert sector.exterior[i] == 0 and sector.exterior[r:] == (q, 2 * q)
    assert np.allclose(sector.electric, 2 * q / 108, atol=1e-15, rtol=0)
    site = np.array([w.index(signal) for w in sector.words])

    def turn(*links):
        return expm(-1j * sector._generator(list(links)))

    left = turn(size)
    right = turn(size - 1)
    sweep = turn(*range(1, size - 1, 2)) @ turn(*range(0, size - 1, 2))
    v = right @ sector.launch()
    v = v[:, None] * np.column_stack([site == r, site != r]) if mark else v[:, None]
    out = np.empty((H + 1, 4, 4))
    rho = np.diag(site == r)
    for j in range(pad, pad + 4):
        router = np.eye(size + 2)
        for k in range(j, i) if j < i else range(j - 1, i - 1, -1):
            gate = turn(k)
            router = gate @ gate @ router
        u = v.copy()
        for n in range(H + 1):
            y = router @ u
            out[n, j - pad] = [
                np.sum(abs(y[site == r]) ** 2),
                np.sum(abs(y[site == i]) ** 2),
                np.linalg.norm(rho @ right @ y) ** 2,
                np.linalg.norm(rho @ right @ left @ y) ** 2,
            ]
            u = sweep @ u
    return out


@pytest.mark.parametrize("alphabet", [(1, 2), (0, 4)])
def test_contacts(alphabet):
    h = 4
    data = s.apparatus(h)
    for start in range(4):
        for mark in (True, False):
            observed = replay(h, start, alphabet, mark)
            expect = (s.forget(data) if mark else data)[:, :, start]
            np.testing.assert_allclose(observed, expect, atol=1e-13, rtol=0)


def test_receipt():
    raw = s.apparatus()
    assert raw.shape == (771, 4, 4, 4) and raw.min() >= 0 and raw.max() <= 1
    np.testing.assert_allclose(s.read(raw)[0], np.eye(4), rtol=0, atol=1e-14)
    # Every individual transfer contributes, even if the detector clicks elsewhere.
    for n in range(10):
        np.testing.assert_allclose(
            s.apparatus(n + 1)[: n + 1], raw[: n + 1], rtol=0, atol=1e-14
        )
    np.testing.assert_allclose(s.ordered(raw), s.field.theory(770), rtol=0, atol=1e-12)
    ctrl = s.forget(raw)
    assert np.array_equal(raw[..., :2], ctrl[..., :2])
    assert abs(s.read(ctrl)).max() < 1e-14
    assert abs(s.ordered(raw)[1] + 0.25 + 0.5j) < 1e-14
    stored = json.loads(s.OUT.read_text())
    fresh = s.result()
    for t in (stored, fresh):
        assert t["stops"] == 771 and t["comparisons"] == 49344
        assert t["size"][0] == 3088 and abs(t["contact"] + 1) < 1e-14
        assert (
            max(t[k] for k in ("error_vs_formula", "error_vs_signs", "erased_peak"))
            < 1e-12
        )
    for old, new in zip(stored["samples"], fresh["samples"], strict=True):
        assert old["n"] == new["n"]
        for k in ("raw", "ordered"):
            np.testing.assert_allclose(old[k], new[k], atol=1e-13, rtol=0)


def test_complex_orientation_is_a_convention(monkeypatch):
    # Reverse every phase including the detector. No sharp probabilities change.
    p = s.apparatus(7)
    monkeypatch.setattr(s, "A", s.A.conjugate())
    monkeypatch.setattr(s, "B", s.B.conjugate())
    np.testing.assert_array_equal(p, s.apparatus(7))
