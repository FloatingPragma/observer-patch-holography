"""Reconstruct the direction, meters and elapsed labels from all 576 receipts."""

from hashlib import sha256
from io import BytesIO
from itertools import product
import json
from zipfile import ZipFile

import numpy as np
import pytest
from scipy.special import ndtr
from scipy.stats import truncnorm

from model.candidate_laws.unison_thread.active_echo import (
    test_echo as audit,
    test_guard,
)
from model.candidate_laws.unison_weave.transport import face
from model.candidate_laws.chime import sphere

VIEW = audit.HERE / "source_view"
SEEDS = range(1791001, 1791033)
BANDS = ("low", "high", "ambient")
ID = audit.ID
SRC = ID[8, 12]
TARGET = ID[0, [16, 4, 3]]
SIGNS = (-1, 1)


def geometry():
    info = dict(faces=audit.FACES, neighbors=sphere.adjacency(audit.FACES))
    jac = np.zeros((42, 120))
    for j in range(42):
        path = face(info, j)
        for a, b in path:
            jac[j, ID[a, b]] = np.sign(a - b) * 2 / (5 * len(path))
    return jac


KICK = geometry()


def draws(a, seed, band, q, n, c):
    """Input custody only. The arrival test below uses measured words and meters."""
    rng = np.random.default_rng(seed)
    rng.integers(7, size=80)
    ballot = rng.permutation(80)
    ballot[[8, 12]] += 80
    assert np.array_equal(a["ballot"], ballot.argsort().argsort())
    raw = rng.normal(size=(n, 528))
    z = raw[:, :240].reshape(n, 2, 120)
    delta = (z[:, 0] - z[:, 1]) / np.sqrt(2)
    if band != "ambient":
        delta[0] = truncnorm.ppf(ndtr(delta[0]), -1e-6, 1e-6)
    sign = np.sign(delta)
    assert not (sign == 0).any()
    sign[:c] *= 1 - 2 * np.unpackbits(a["mask"], axis=1).astype(int)
    assert np.array_equal(np.packbits(sign > 0, axis=1), a["winner"])
    split = sign * abs(delta) * np.sqrt(3)
    start = z[0].mean(0) * np.sqrt(6)
    np.testing.assert_allclose(
        a["first"], [start + split[0], start - split[0]], atol=1e-12, rtol=0
    )
    np.testing.assert_allclose(
        (a["lo"] - a["hi"]) / 2, split[:, audit.PORTS], atol=1e-12, rtol=0
    )
    # Independent check of the selected error bands and central update.
    noise = raw[:2, -120:] * np.sqrt(3)
    if band != "ambient":
        u = 0.47 if band == "low" else 0.53
        e = ID[0, 16]
        noise[1, e] = (
            q
            * np.sqrt(3)
            * truncnorm.ppf(
                ndtr(raw[1, 408 + e]),
                (u - 0.002) / np.sqrt(3),
                (u + 0.002) / np.sqrt(3),
            )
        )
    field = a["rate"] - np.sqrt(3) * raw[:2, 240:408].reshape(2, 42, 4)
    return sign > 0, noise, field


def verify_words(a, q, s, win):
    """Check both copies, including all post-release contacts through consent."""
    lab = a["lab"].astype(int)
    word = a["word"].astype(int)
    own = np.arange(80)[None, :, None]
    edges = ID[own, lab]
    assert (edges >= 0).all() and (np.diff(np.sort(lab, axis=-1), axis=-1) > 0).all()
    slots = (edges * 2 + (own > lab)).reshape(len(lab), -1).argsort(1)
    both = np.take_along_axis(word.reshape(len(word), -1), slots, axis=1)
    left = both[:, ::2]
    x, y = left // 27, left // 9 % 3
    u = (x + y + win) // 2
    v = x + y - u
    assert np.array_equal(left, 27 * x + 9 * y + 3 * u + v)
    assert np.array_equal(both[:, 1::2], 27 * y + 9 * x + 3 * v + u)
    initial = np.ones(80, int)
    initial[[0, 79, 8, 12]] += [q, -q, -s, s]
    start, end = word // 27, word // 3 % 3
    assert np.array_equal(start[0, :, 0], initial)
    assert np.array_equal(start[:, :, 1:], end[:, :, :-1])
    assert np.array_equal(start[1:, :, 0], end[:-1, :, -1])
    assert np.all(end[-1, :, -1] == 1)
    assert np.all((end[:-1, :, -1] != 1).sum(1) == 2)
    assert np.array_equal(abs(a["hand"]), (start != end).any(2) & (end[:, :, -1] == 1))
    impulses = np.zeros((2, 120))
    impulses[0, SRC] = s
    assert np.array_equal((u - x)[:2], impulses)
    # Verify the slot theorem independently at all homes up to launch.
    i, j = audit.PAIRS.T
    delta = start[1:3, i, 0] - start[1:3, j, 0]
    score = np.zeros((3, 120))
    score[1:] = delta * a["close"] - abs(delta) / 2
    gap = np.diff(score[np.arange(3)[:, None, None], edges[:3]], axis=-1)
    assert (gap <= 0).all()
    assert (np.diff(a["ballot"][lab[:3]].astype(int), axis=-1)[gap == 0] < 0).all()
    return impulses


def journey(a, q, band, s, c, win):
    # Request and first return labels from A alone, before tracing B.
    x, y = abs(a["lo"][1, 0, :2] - a["hi"][1, 0, :2])
    assert x != y
    X = 1 if x > y else -1
    route = audit.OUT[X] + audit.BACK[1:]
    margin = q * a["close"][1, ID[0, route[1]]] - 0.5
    assert margin != 0
    incoming = (a["word"][:c, 0] == (52 if q > 0 else 28)) & (a["lab"][:c, 0] == 4)
    (returned,) = np.where(incoming)[0] + 1
    assert 5 <= returned == c <= 14
    # Independent scan by directed edge, including multiple transfers in one write.
    departures = a["word"][2:c] == (68 if q > 0 else 12)
    t, h, slot = np.where(departures)
    line = {
        (u, v): (k + 3, i)
        for k, u, i, v in zip(t, h, slot, a["lab"][2:c][departures], strict=True)
    }
    steps = list(zip(route, route[1:]))
    assert len(t) == len(line) == 11 and set(line) == set(steps)
    times = np.array([line[p][0] for p in steps])
    assert times[0] == 3 and times[10] == returned
    assert times[8] - times[7] == 2
    assert np.isin(np.delete(np.diff(times), 7), [0, 1]).all()
    for k, j in enumerate(np.diff(times)):
        if j == 0:
            (receive,) = np.flatnonzero(
                a["lab"][times[k] - 1, route[k + 1]] == route[k]
            )
            assert receive < line[steps[k + 1]][1]
    test_guard.check_switches(
        a, c, q, win, {3: route[1], 4: route[1]}, {times[8]: 7, times[8] + 1: 7}
    )
    prompt = times[1] == 3
    assert prompt == (margin > 0)
    if X > 0 and band != "ambient":
        assert prompt == (q * s == 1 if band == "low" else q * s != -1)
    return np.array([X, int(prompt), times[7], returned - 3], int)


@pytest.fixture(scope="module")
def archive():
    doc = json.loads((VIEW / "manifest.json").read_bytes())
    assert (
        doc["source"]
        == sha256((audit.HERE / "SOURCE_PLAN.md").read_bytes()).hexdigest()
    )
    rows = {}
    with ZipFile(VIEW / "recordings.zip") as files:
        assert len(doc["cases"]) == len(files.namelist()) == 576
        for k, setting in enumerate(product(SEEDS, BANDS, SIGNS, (-1, 0, 1))):
            name = f"{k:04}"
            record = doc["cases"][name]
            seed, band, q, s = setting
            assert tuple(record["setting"]) == setting and record["strict"] == 1 + abs(
                s
            )
            seals = record["seals"]
            assert sorted(h["receiver"] for h in seals) == [0, 6, 8, 12, 79]
            assert len({h["active_sha256"] for h in seals}) == 1
            n, c = record["writes"], record["controlled"]
            assert n > c and all(
                h["last_repair"] == n and h["seal"] == 1 + h["last_receipt"]
                for h in seals
            )
            raw = files.read(name + ".npz")
            assert sha256(raw).hexdigest() == record["file"]
            with np.load(BytesIO(raw)) as z:
                a = dict(z)
            win, noise, field = draws(a, seed, band, q, n, c)
            impulses = verify_words(a, q, s, win)
            inc = impulses + (2 * field[:, :, 1] - 3 * field[:, :, 3]) @ KICK
            np.testing.assert_allclose(
                a["close"], noise + inc.cumsum(0), rtol=0, atol=1e-11
            )
            rows[setting] = journey(a, q, band, s, c, win), a["close"], a["rate"]
    return rows


def test_measured_phase(archive):
    # Both oriented rings. The hexagon avoids home zero.
    orientation = -np.sign(KICK[:, SRC])
    assert orientation[0] == 1 and np.count_nonzero(orientation) == 2
    other = np.flatnonzero(orientation < 0).item()
    assert not KICK[other, TARGET].any()
    phase = np.exp(1j * orientation[:, None] * np.array([1 / 9, -1 / 6]))
    u = 12 / 25 * (np.sin(1 / 9) + np.sin(1 / 6))
    for seed, band, q in product(SEEDS, BANDS, SIGNS):
        (rm, cm, lm), (rz, cz, lz), (rp, cp, lp) = [
            archive[seed, band, q, s] for s in (-1, 0, 1)
        ]
        assert rm[0] == rp[0] == rz[0]
        assert (
            abs((cm[0, SRC] ** 2 + cp[0, SRC] ** 2 - 2 * cz[0, SRC] ** 2) / 24 - 1 / 12)
            < 1e-12
        )
        assert np.array_equal(lm[0], lp[0]) and np.array_equal(lm[0], lz[0])
        d = lz[1] - lm[1]
        forward = phase * (d[:, ::2] + 1j * d[:, 1::2])
        np.testing.assert_allclose(
            (lp - lz)[1].reshape(42, 2, 2),
            np.stack((forward.real, forward.imag), axis=2),
            atol=1e-10,
            rtol=0,
        )
        predicted = cz[1] + (2 * forward[:, 0].imag - 3 * forward[:, 1].imag) @ KICK
        predicted[SRC] += 1
        np.testing.assert_allclose(predicted, cp[1], atol=1e-10, rtol=0)
        if band != "ambient":
            np.testing.assert_allclose(
                (cp - cz)[1, TARGET], [u, -u, 0], atol=0.000224, rtol=0
            )
            np.testing.assert_allclose(
                (cm - cz)[1, TARGET], [-u, u, 0], atol=0.000224, rtol=0
            )
        if rp[0] < 0:
            assert rm[1] == rp[1] == rz[1]


def counts(z):
    return dict(
        decreases=(z < 0).sum(),
        ties=(z == 0).sum(),
        increases=(z > 0).sum(),
        mean=z.mean(),
    )


def test_timing(archive):
    report = json.loads((audit.HERE / "source.json").read_bytes())
    fields = ("onward", "receipt", "duration")
    assert report["histories"] == len(report["observations"]) == len(archive)
    assert report["matched_triples"] == 192 and report["writes"] == 27167
    for i, ((_, _, q, _), (row, close, _)) in enumerate(archive.items()):
        edge = ID[0, audit.OUT[row[0]][1]]
        assert report["observations"][f"{i:04}"] == dict(
            zip(("x", *fields), row, strict=True), gap=q * close[1, edge] - 0.5
        )

    # Each entry gives prompt totals for qs = -1,0,1, followed by
    # (earlier, equal, later, mean) on A's elapsed labels after pairing q.
    tied = (0, 12, 0, 0)
    short = (11, 4, 5, -0.7)
    expected = {
        ("low", 1): ([0, 0, 40], short, (12, 3, 5, -0.375)),
        ("high", 1): ([0, 40, 40], short, (5, 4, 11, 0.375)),
        ("ambient", 1): ([14, 16, 17], (2, 14, 4, 0), (4, 13, 3, 0.025)),
        ("low", -1): ([10] * 3, tied, tied),
        ("high", -1): ([10] * 3, tied, tied),
        ("ambient", -1): ([10] * 3, (0, 11, 1, 1 / 24), (1, 11, 0, -1 / 48)),
    }
    for band in BANDS:
        all_rows = np.array(
            [
                [[archive[seed, band, q, q * r][0] for r in (-1, 0, 1)] for q in SIGNS]
                for seed in SEEDS
            ]
        )
        for x in SIGNS:
            key = f"{band} X{x:+}"
            rows = all_rows[all_rows[:, 0, 0, 0] == x]
            assert (rows[..., 0] == x).all()
            prompt, signed, even = expected[band, x]
            assert rows[..., 1].sum((0, 1)).tolist() == prompt
            for k, field in enumerate(fields, 1):
                contrasts = rows[..., k] @ np.array([[-1, 0.5], [0, -1], [1, 0.5]])
                for j, mode in enumerate(("signed", "even")):
                    result = counts(contrasts[..., j].mean(1))
                    assert result == report["by_seed"][key][field][mode]
                    if field == "duration":
                        assert tuple(result.values()) == (signed, even)[j]
                    for i, q in enumerate(SIGNS):
                        per_probe = report["by_probe"][f"{key} q{q:+}"]
                        assert counts(contrasts[:, i, j]) == per_probe[field][mode]
