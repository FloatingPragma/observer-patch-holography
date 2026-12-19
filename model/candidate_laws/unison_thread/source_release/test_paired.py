"""Read the delivered windows only. No runs, seeds as random streams or latent hand values."""

from collections import Counter
import json
from math import comb

import numpy as np
import pytest
from scipy.linalg import expm

from ...chime import memory, ports, sphere
from ...unison_spindle.law import G
from ...unison_weave.law import colours, FACE
from . import paired, run

REPORT = json.loads((run.HERE / "paired.json").read_bytes())
EDGES, _, SLOTS, _ = memory.chart(dict(faces=sphere.sphere(1)))
IDX = np.full((80, 80), -1)
for seam in range(120):
    a, b = np.where(SLOTS == seam)[0]
    IDX[a, b] = IDX[b, a] = seam
PEERS = [8, 16, 15]
PORT = FACE[np.bitwise_xor.reduce(colours(1)[EDGES], axis=1) - 1]


@pytest.fixture(scope="module")
def arms():
    data = {}
    for (seed, q, s, perm, bits), info, p in paired.windows():
        i = seed - 1741001
        assert (q, perm) == ((-1, 1)[i // 6 % 2], i % 6)
        assert len(info["full"]) == 64 and all(
            h["seal"] >= h["last_receipt"] >= info["writes"] for h in info["seals"]
        )
        word = p["word"]
        old, new = word // 27, word // 3 % 3
        active = (old != new).any(2) & (new[:, :, -1] == 1)
        assert np.array_equal(active, abs(p["hand"]))
        assert not active[:2, 12].any()
        if bits is None:
            assert not active[2, :12].any()
            assert active[2, 12] and active[:2].sum() == 2 * abs(s)
            changed = old[:, 12] != new[:, 12]
            assert changed.sum() == 1 and p["lab"][:, 12][changed].item() == 15
            assert word[:, 12][changed].item() == (22 if q < 0 else 58)
        data[i, s, bits] = p
    assert set(data) == {
        (i, s, b)
        for i in range(384)
        for s in (-1, 0, 1)
        for b in ([None, *range(8)] if i < 12 else [None])
    }
    return data


def test_releases(arms):
    moves = Counter()
    for (i, s, bits), p in arms.items():
        if bits is None:
            continue
        held = arms[i, s, None]
        for k, a in p.items():
            assert (
                np.array_equal(a, held[k])
                if a.ndim == 1
                else np.array_equal(a[:2], held[k][:2])
            )
        edges = IDX[12, PEERS]

        def angle(a):
            return (a["lo"][2, edges] - a["hi"][2, edges]) / np.sqrt(12)

        np.testing.assert_allclose(abs(angle(p)), abs(angle(held)), atol=1e-12, rtol=0)
        assert (angle(p) > 0).tolist() == [bool(bits & (1 << j)) for j in range(3)]
        q = -1 if i < 6 else 1
        dest = None
        for peer, word in zip(p["lab"][2, 12], p["word"][2, 12], strict=True):
            assert word // 27 == 1 + q and word // 9 % 3 == 1
            if word // 3 % 3 == 1:
                assert word % 3 == 1 + q
                dest = int(peer)
                break
        moves[q, s, dest] += 1
    for q in (-1, 1):
        for s in (-1, 0, 1):
            nums = [moves[q, s, d] for d in [*PEERS, None]]
            assert nums == REPORT["movement"][f"q{q}_s{s}"]
            assert sum(nums[:2]) == (30 if s else 28)


FREE_BACK = expm(1j * np.pi * G / 6)


def adjoint(p, order):
    """Run the detector projector backwards through the recorded pulse word."""
    start = np.array([1.0, 0, 0, 1.0, 0]) / np.sqrt(2)
    v = start
    for t in (2, 1, 0):
        for peer in reversed(order[t]):
            e = IDX[12, peer]
            z = (p["lo"][t, e] - p["hi"][t, e]) / np.sqrt(12) * (1 if peer > 12 else -1)
            assert abs(abs(z) - (0, np.pi / 4, np.pi / 2)[t]) < (1e-6, 0.01, 0.01)[t]
            v = expm(-1j * z * ports.H[PORT[e]]) @ v
        v = FREE_BACK @ v
    return abs(start @ v) ** 2


def test_stationary(arms):
    hits = positives = 0
    expected = variance = log_lr = 0.0
    pairs = Counter()
    for i in range(384):
        a, blank, b = [arms[i, s, None] for s in (-1, 0, 1)]
        e = IDX[0, 4]
        sums = [p["lo"][0, e] + p["hi"][0, e] for p in (a, blank, b)]
        assert sums[0] == sums[1] == sums[2] != 0
        s = int(np.sign(sums[0]))
        p = arms[i, s, None]
        pairs[a["hand"][2, 12], b["hand"][2, 12]] += 1
        y = int(p["hand"][2, 12])
        hits += y == -s
        positives += y == 1
        native, rival = [adjoint(p, rec["lab"][:, 12]) for rec in (p, blank)]
        expected += native
        variance += native * (1 - native)
        log_lr += np.log(native / rival if y == 1 else (1 - native) / (1 - rival))
    assert hits == REPORT["hits"] == 261
    assert pairs == {(-1, -1): 180, (1, -1): 123, (1, 1): 81}
    tail = sum(comb(384, k) for k in range(hits, 385)) / 2**384
    assert tail == pytest.approx(REPORT["one_sided"], rel=1e-12, abs=0)
    clock = REPORT["clock"]
    assert positives == clock["plus"] == 152
    for k, v in (
        ("expected", expected),
        ("sd", np.sqrt(variance)),
        ("log_e_vs_blank_order", log_lr),
    ):
        assert v == pytest.approx(clock[k], abs=1e-10)


@pytest.mark.parametrize("mask", [None, 0])
def test_wrong_activation_rejected(arms, mask):
    p = arms[0, -1, mask]
    wrong = p["hand"].copy()
    wrong[1, 12] = 1
    with pytest.raises((AssertionError, ValueError)):
        paired.verify((1741001, -1, -1, 0, mask), {**p, "hand": wrong})
