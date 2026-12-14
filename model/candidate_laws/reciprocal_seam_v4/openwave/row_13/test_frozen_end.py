"""Exact checks of the nine exterior questions and a guide-wide positive control."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import frozen_end as f, slot_floor

D = json.loads(Path(f.__file__).with_suffix(".json").read_bytes())


def check_matrix(row, start, name):
    settings = row["settings"]
    words = [word for _, word in settings]
    assert len(set((j, w) for j, w in settings)) == 3
    assert {j for j, _ in settings} == {1, 2}
    assert all(w[start : start + 6] == "111111" for w in words)
    assert all(
        "".join(sorted(w)) == ("0111111455" if name == "N" else "0111111445")
        for w in words
    )
    assert len({w[:start].count("5") for w in words}) == 1
    v = row["probabilities"]
    assert len(v) == 9 and min(v) >= 0 and max(v) < 120_000_000
    a, b, c = [2 * (x - 4_000_000) for x in v[:3]]
    h = []
    cross = False
    for k, (i, j) in enumerate(combinations(range(3), 2)):
        real = 2 * v[3 + 2 * k] - v[i] - v[j]
        imag = v[i] + v[j] - 2 * v[4 + 2 * k]
        h.append((real, imag))
        if settings[i][0] != settings[j][0] and real**2 + imag**2 > 8_000_000**2:
            cross = True
    assert cross
    (x, y), (r, s), (p, q) = h
    assert a > 0 and a * b > x * x + y * y
    assert a * b * c + 2 * ((x * p - y * q) * r + (x * q + y * p) * s) > a * (
        p * p + q * q
    ) + b * (r * r + s * s) + c * (x * x + y * y)


def test_rank_and_line_overlap():
    assert D["source"] == f.m.header()
    assert D["unit"] == 10**12
    for name in ("N", "P"):
        assert len(D[name]) == 4
        for stop in D[name]:
            assert len(stop) == 5
            for i, row in enumerate(stop):
                check_matrix(row, i, name)


def test_coherent_control():
    start = json.loads(Path(f.__file__).with_name("split_mark.json").read_bytes())
    for name, tail, square, bound in (("N", "5", 28, 0.843), ("P", "4", 37, 0.906)):
        g, Q = slot_floor.complementary(name)
        w, _, _, cuts = g.data
        z = np.zeros((len(w), 5))
        for slots, amp in (("04", 1), ("40", -1)):
            word = np.array(list(map(int, "1115" + slots + "111" + tail)))
            (k,) = np.flatnonzero((w == word).all(axis=1))
            assert np.sum(cuts[k] ** 2) == square
            assert f.m.a.masks(w[k : k + 1])[3][0]
            z[k] = g.det * (amp / np.sqrt(2))
        z = z.ravel()
        assert np.linalg.norm(z - Q @ (Q.T @ z)) < 1e-11
        assert np.linalg.norm(f.m.split(g, z[:, None]).ravel() - z) < 1e-11
        h = g.generator(f.m.s.LAYERS[0])
        price = 3 * np.pi / 4 + square / 108
        assert abs(z @ (h @ z) - price) < 1e-10
        panel = np.array(start[name][0][0])[:, :4] / start["unit"]
        a, b, x, y = panel[0] + (np.pi / 2) * panel[1:].sum(0)
        mean = (a + b) / 2
        top = mean + np.linalg.norm([a - mean, x - mean, y - mean])
        assert (price - top - 4 * 0.00002 * (1 + np.pi)) / 2 > bound
    # In basis x⊗z, z⊗x. The return comparison distinguishes the same local mixture.
    V = (np.eye(2) + 1j * np.fliplr(np.eye(2))) / np.sqrt(2)
    assert abs(V[0, 0]) ** 2 > 0.49999
    for gate, p in ((V, 0), (V.conj().T, 1)):
        assert abs(abs((gate @ V)[0, 0]) ** 2 - p) < 1e-12
        assert abs(np.sum(abs(gate[0, :]) ** 2) / 2 - 0.5) < 1e-12


def test_whole_orientation_swap_defect():
    rec = json.loads(Path(f.__file__).with_name("matched_receiver.json").read_bytes())
    assert all(rec[k] == a for k, a in D["source"].items())
    for name, gap, floor in (("N", 0.061, 0.0108), ("P", 0.079, 0.0155)):
        panel = rec[name]["whole"]
        lc = panel["receiver"][0][0] / rec["unit"]
        split = panel["split"][0][0] / rec["unit"]
        lo, hi = lc - 0.00002, lc + split + 0.00004
        assert 0 < lo < hi < 1
        assert min(p * (1 - p) for p in (lo, hi)) * gap**2 > 4 * floor**2
