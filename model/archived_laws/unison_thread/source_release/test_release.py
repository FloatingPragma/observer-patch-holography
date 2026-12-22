"""Audit the saved three-write windows. No settlement or hidden simulator state."""

from collections import Counter
from itertools import permutations, product
import json

import numpy as np
import pytest
from scipy.special import ndtr
from scipy.stats import truncnorm

from ...chime import memory, sphere
from ...unison_weave.transport import face
from . import read, run

REPORT = json.loads((run.HERE / "report.json").read_bytes())
PEERS = [8, 16, 15]


@pytest.fixture(scope="module")
def archive():
    return {k: p for k, _, p in read.packets()}


def test_preflight_and_receipts(archive):
    planned = set()
    for q, s in product([-1, 1], [-1, 0, 1]):
        for group in ["fine", "wide", "ambient"]:
            for i, mask in product(range(1 if group == "ambient" else 6), range(8)):
                planned.add((1721001, group, i, q, s, mask))
        planned.update((n, "release", 0, q, s, None) for n in range(1722001, 1722033))
    assert set(archive) == planned and len(planned) == 816
    assert (REPORT["runs"], REPORT["writes"], REPORT["strict"]) == (816, 25031, 1360)
    result = read.assay()
    for key, value in result.pop("forecast").items():
        for col, x in value.items():
            assert x == pytest.approx(REPORT["forecast"][key][col], rel=0, abs=1e-13)
    assert result == {k: v for k, v in REPORT.items() if k != "forecast"}
    key = next(iter(archive))
    for name in ["lab", "word", "hand"]:
        bad = archive[key][name].copy()
        bad.flat[0] ^= 1
        with pytest.raises((ValueError, AssertionError)):
            read.verify({**archive[key], name: bad}, key[3], key[4])


def geometry():
    faces = sphere.sphere(1).tolist()
    chart = dict(faces=faces, neighbors=sphere.adjacency(faces))
    slots = memory.chart(chart)[2]
    ends = np.array([np.where(slots == i)[0] for i in range(120)])
    idx = np.full((80, 80), -1)
    a, b = ends.T
    idx[a, b] = idx[b, a] = np.arange(120)
    kick = np.zeros((42, 120))
    for v in range(42):
        path = face(chart, v)
        for i, j in path:
            kick[v, idx[i, j]] = np.sign(i - j) * 2 / (5 * len(path))
    return idx, ends, kick


def check_draws(key, p, idx, kick, blank):
    """Subtract the instrument errors directly from the recorded loop channels.
    Reconstruct central increments from those traces and the known first gain.
    Compare every opening and closing against independent raw-stream transforms.
    """
    seed, group, perm, q, s, mask = key
    ids = idx[12, PEERS]
    direction = np.sign(np.array(PEERS) - 12)
    rng = np.random.default_rng(seed)
    rng.integers(7, size=80)
    ballot = rng.permutation(80)
    ballot[[0, 4]] += 80
    assert np.array_equal(p["ballot"], ballot.argsort().argsort())
    central = np.zeros(120)
    for t in range(3):
        raw = rng.standard_normal((2, 120))
        angle = (raw[0] - raw[1]) / np.sqrt(2)
        if t == 0 and group != "release":
            angle = truncnorm.ppf(ndtr(angle), -1e-6, 1e-6)
        signs = np.sign(angle)
        signs[idx[79, idx[79] >= 0]] = q
        if t < 2:
            signs[ids] = q * direction
        elif mask is not None:
            signs[ids] = 2 * ((mask >> np.arange(3)) & 1) - 1
        shift = np.sqrt(3) * signs * abs(angle)
        mean = central + np.sqrt(6) * raw.mean(0)
        np.testing.assert_allclose(p["lo"][t], mean + shift, atol=1e-12, rtol=0)
        np.testing.assert_allclose(p["hi"][t], mean - shift, atol=1e-12, rtol=0)
        if t == 2:
            break
        error = np.sqrt(3) * rng.standard_normal((42, 4))
        loops = p["rate"][t] - error
        # Both source rings. The other 40 are unchanged. Test the absolute
        # phase law after subtracting raw errors, separately from read.predict.
        if t == 1:
            orientation = -np.sign(kick[:, idx[0, 4], None])
            phase = np.exp(1j * s * orientation * np.array([1 / 9, -1 / 6]))
            base = blank["rate"][t] - error
            target = phase * (base[:, ::2] + 1j * base[:, 1::2])
            assert np.max(abs(target - loops[:, ::2] - 1j * loops[:, 1::2])) < 1e-12
        central += (2 * loops[:, 1] - 3 * loops[:, 3]) @ kick
        if t == 0:
            central[idx[0, 4]] += s
        noise = np.sqrt(3) * rng.standard_normal(120)
        if t == 1 and group in ("fine", "wide"):
            radius = 0.03 if group == "fine" else 0.6
            order = list(permutations(range(3)))[perm]
            c = np.array([-radius, 0, radius]) / np.sqrt(3)
            d = 0.002 / np.sqrt(3)
            draws = truncnorm.ppf(ndtr(noise[ids] / np.sqrt(3)), c - d, c + d)
            noise[ids] = np.sqrt(3) * direction * draws[list(order)]
        np.testing.assert_allclose(p["close"][t], central + noise, atol=1e-12, rtol=0)


def test_raw_draws_and_all_slots(archive):
    idx, ends, kick = geometry()
    home = np.arange(80)[None, :, None]
    a, b = ends.T
    for key, p in archive.items():
        seed, group, perm, q, s, bits = key
        check_draws(key, p, idx, kick, archive[seed, group, perm, q, 0, bits])
        lab = p["lab"]
        edge = idx[home, lab]
        assert (edge >= 0).all() and (np.diff(np.sort(lab, axis=-1)) > 0).all()
        # Sort both endpoint words by seam and owner. Each output digit must
        # agree with the opposite copy and the actual fair comparison.
        slots = (edge * 2 + (home > lab)).reshape(3, -1).argsort(1)
        words = np.take_along_axis(p["word"].reshape(3, -1), slots, 1)
        left, right = words[:, ::2], words[:, 1::2]
        x, y = left // 27, left // 9 % 3
        z = (x + y + (p["lo"] > p["hi"])) // 2
        w = x + y - z
        assert np.array_equal(left, 27 * x + 9 * y + 3 * z + w)
        assert np.array_equal(right, 27 * y + 9 * x + 3 * w + z)
        expected = np.zeros((2, 120), int)
        expected[0, idx[0, 4]] = s
        assert np.array_equal((z.astype(int) - x)[:2], expected)
        old, new = p["word"] // 27, p["word"] // 3 % 3
        start = np.ones(80, int)
        start[[0, 4, 12, 79]] += [-s, s, q, -q]
        assert np.array_equal(start, old[0, :, 0])
        assert np.array_equal(old[:, :, 1:], new[:, :, :-1])
        assert np.array_equal(old[1:, :, 0], new[:-1, :, -1])
        assert np.array_equal(
            (old != new).any(2) & (new[:, :, -1] == 1), abs(p["hand"])
        )
        # Independent ordering check, including all equal-work ballot ties.
        delta = old[:, a, 0].astype(int) - old[:, b, 0]
        score = np.zeros_like(delta, float)
        score[1:] = delta[1:] * p["close"] - abs(delta[1:]) / 2
        gaps = np.diff(score[np.arange(3)[:, None, None], edge], axis=-1)
        assert (gaps <= 0).all()
        assert (np.diff(p["ballot"][lab].astype(int), axis=-1)[gaps == 0] < 0).all()


def test_shifts_and_first_destinations(archive):
    idx = geometry()[0]
    u = 12 / 25 * (np.sin(1 / 9) + np.sin(1 / 6))
    v = 5 * u / 6
    shifts = [
        (0, [4, 16, 3], [1 - u - v, u, v]),
        (4, [0, 8, 7], [u + v - 1, -u, -v]),
        (12, PEERS, [u, -u, 0]),
    ]
    hits = Counter()
    misses = Counter()
    for (seed, group, i, q, s, mask), p in archive.items():
        zero = archive[seed, group, i, q, 0, mask]
        shift = p["close"] - zero["close"]
        assert abs(shift[0, idx[0, 4]] - s) < 1e-12
        if group != "release":
            for h, peers, ideal in shifts:
                actual = shift[1, idx[h, peers]] * np.sign(np.array(peers) - h)
                assert np.max(abs(actual - s * np.array(ideal))) < 224e-6

        def move(packet):
            for peer, word in zip(
                packet["lab"][2, 12], packet["word"][2, 12], strict=True
            ):
                assert word // 27 == 1 + q and word // 9 % 3 == 1
                if word // 3 % 3 == 1:
                    assert word % 3 == 1 + q
                    return int(peer)
            return None

        dest = move(p)
        hits[group, q, s, dest] += 1
        if s == 1:
            misses[group] += dest != move(zero)
    assert [misses[g] for g in ("fine", "wide", "ambient", "release")] == [26, 0, 0, 1]
    for group, data in REPORT["counts"].items():
        for q, s in product([-1, 1], [-1, 0, 1]):
            counts = [hits[group, q, s, d] for d in PEERS + [None]]
            assert counts == data[f"q{q}_s{s}"]["actual"]
            if group in ("fine", "wide"):
                assert sum(counts[:2]) == (30 if group == "fine" and s else 28)
