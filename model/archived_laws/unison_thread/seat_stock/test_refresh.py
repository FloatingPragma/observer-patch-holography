"""Independent reconstruction of the two local seat readers and their controls."""

from collections import Counter
from hashlib import sha256
from io import BytesIO
import json
from zipfile import ZipFile

import numpy as np
import pytest

from model.candidate_laws.unison_thread.seat_stock import test_eight as base

VIEW = base.HERE / "refresh_view"
SEED = 1552002
EDGES = list(base.EDGES)
OUTSIDE = (294, 213, 300, 221)


def local294(words, appointments):
    """Only the fifth word triple and the next appointment order."""
    if words[0] == 50:
        return None
    if tuple(words) == (52, 70, 70):
        return 294
    if tuple(words) == (52, 70, 68):
        return 300
    assert tuple(words) == (52, 68, 40)
    return 221 if appointments[1] == 213 else 213


def local295(words, appointments):
    """Return -1 when the requested local word has never arrived."""
    if words[4, 0] == 70:
        return None
    assert words[4, 0] == 68
    if appointments[1] != 294:
        return 294
    if len(words) < 12:
        return -1
    if tuple(words[11]) == (40, 52, 80):
        return 300
    if len(words) < 36:
        return -1
    return 213 if tuple(words[35]) == (30, 40, 40) else 221


def custody(w, lab):
    """Trace the originating double until its measured landing on write five."""
    at = 274
    for t in range(5):
        k = 0
        while k < 3:
            assert w[t, at, k] in (68, 70)
            if w[t, at, k] == 68:
                old, at = at, lab[t, at, k]
                (k,) = np.flatnonzero(lab[t, at] == old)
                assert w[t, at, k] == 52
            k += 1
        if t < 4:
            assert at == (137, 137, 292, 295)[t]
    return int(at)


def gains(w, lab, addr):
    lower = np.arange(320)[:, None] < lab
    i, k = np.where(lower)
    g = np.empty(480, int)
    g[addr[i, lab[i, k]]] = w[i, k] // 3 % 3 - w[i, k] // 27
    return g


def packet_check(data, info, addr, prior, seed, n):
    lab, w = data["lab"], data["word"].astype(int)
    assert w.shape == lab.shape == (n, 320, 3) and n >= 6
    for col, length in (("word", 4), ("hand", 4), ("lab", 5)):
        assert np.array_equal(data[col][:length], prior[col][:length])
    assert np.all(np.sort(lab) == np.sort(info["neighbors"]))

    # Infer opening means and the common loop kick from the unchanged history.
    old = np.random.default_rng(SEED)
    old.integers(7, size=320)
    assert np.array_equal(old.permutation(320), info["ballots"])
    opening = old.normal(size=(5, 2088))[-1]
    reference_close = prior["lo"][5] - np.sqrt(6) * old.normal(size=480)
    orig = opening[:960].reshape(2, 480)
    stream = np.random.default_rng([SEED, 180, seed])
    fresh = stream.normal(size=(2, 7))
    for i, name in enumerate(("lo", "hi")):
        reference = prior[name][4, EDGES]
        expected = reference + np.sqrt(6) * (fresh[i] - orig[i, EDGES])
        np.testing.assert_allclose(data[name], expected, rtol=0, atol=1e-13)
    close_noise = stream.normal(size=1128)[-480:]
    relative = gains(w[4], lab[4], addr) - gains(
        prior["word"][4].astype(int), lab[4], addr
    )
    measured = reference_close + relative + np.sqrt(3) * close_noise
    np.testing.assert_allclose(measured, data["close"], atol=1e-13, rtol=0)
    win = np.unpackbits(data["winner"], axis=1)
    expected = prior["lo"][:5] > prior["hi"][:5]
    expected[4, EDGES] = fresh[0] > fresh[1]
    assert np.array_equal(win[:5], expected)
    offers = stream.normal(size=(n - 5, 2088))[:, :960]
    assert np.array_equal(win[5:], offers[:, :480] > offers[:, 480:])

    # In permanent edge order, both partners must report the same split.
    own = np.arange(320)[None, :, None]
    nums = 2 * addr[own, lab] + (own > lab)
    order = np.argsort(nums.reshape(n, -1), axis=1)
    pairs = np.take_along_axis(w.reshape(n, -1), order, 1)
    lower = pairs[:, ::2]
    a, b = lower // 27, lower // 9 % 3
    x = (a + b + win) // 2
    y = a + b - x
    assert np.array_equal(lower, 27 * a + 9 * b + 3 * x + y)
    assert np.array_equal(pairs[:, 1::2], 27 * b + 9 * a + 3 * y + x)
    assert ((a * b == 0) & (a + b == 2)).sum() == 41
    before, after = w // 27, w // 3 % 3
    assert np.array_equal(before[:, :, 1:], after[:, :, :2])
    assert np.array_equal(before[1:, :, 0], after[:-1, :, -1])
    end = after[:, :, -1]
    assert np.array_equal(abs(data["hand"]), (end == 1) & (before != after).any(2))
    assert (
        (end[:-1].max(1) == 2).all()
        and (end[-1] == 0).sum() == 18
        and end[-1].max() == 1
    )

    # Verify arrivals, the terminal comparisons and the independent tree forecast.
    assert np.all(before[4, base.RIGHT, base.SLOTS] == 1)
    assert np.array_equal(lab[4, base.LEFT, base.SLOTS], base.RIGHT)
    assert np.array_equal(lab[4, base.RIGHT, base.SLOTS], base.LEFT)
    seat = custody(w, lab)
    assert np.array_equal(end[4, list(base.SEATS)], 1 + (np.array(base.SEATS) == seat))
    forecast = 295
    for i, j, smaller in zip(
        base.LEFT, base.RIGHT, data["lo"] > data["hi"], strict=True
    ):
        if i == forecast:
            forecast = min(i, j) if smaller else max(i, j)
    assert forecast == seat
    return seat


def appointments(data, info, addr, seat):
    # Reconstruct the full stable order on write six before narrowing to the
    # two local ballot positions. The rank reader never receives these scores.
    partners = np.asarray(info["partners"])
    assert partners[294:296].tolist() == [[295, 213, 300], [293, 294, 292]]
    loads = data["word"][4, :, -1].astype(int) // 3 % 3
    h = np.arange(320)[:, None]
    gap = (loads[:, None] - loads[partners]) * np.sign(partners - h)
    score = gap * data["close"][addr[h, partners]] - abs(gap) / 2
    ranked = np.take_along_axis(partners, np.argsort(-score, kind="stable"), 1)
    assert np.array_equal(ranked, data["lab"][5])
    for home, eligible in ((294, (213, 221)), (295, OUTSIDE)):
        if seat in eligible:
            first, middle, last = partners[home]
            assert loads[first] == loads[home] == loads[last] == 1
            assert score[home, 0] == score[home, 2] == 0
            assert loads[middle] == 1 + int(seat == middle)
            if seat == middle:
                assert score[home, 1] != 0
                yield abs(score[home, 1])
            else:
                assert score[home, 1] == 0


def test_refresh():
    info, addr, prior = base._ordinary()
    meta = json.loads((VIEW / "manifest.json").read_bytes())
    for tag, path in (
        ("source", base.settle.ROOT / (base.KEY + ".npz")),
        ("prior", base.settle.ROOT / "manifest.json"),
        ("plan", base.HERE / "PLAN.md"),
        ("refresh", base.HERE / "REFRESH_PLAN.md"),
    ):
        assert sha256(path.read_bytes()).hexdigest() == meta[tag]
    keys = [f"{i:03}" for i in range(256)]
    assert list(meta["cases"]) == keys
    seats, answers = Counter(), Counter()
    rows, margins = [], []
    hidden, changed = 0, 0
    with ZipFile(VIEW / "recordings.zip") as z:
        assert z.namelist() == [k + ".npz" for k in keys]
        for i, key in enumerate(keys):
            m = meta["cases"][key]
            n, seals = m["writes"], m["seals"]
            assert m["setting"] == i and m["strict"] == 41
            assert [s["receiver"] for s in seals] == [0, 319, 294, 295]
            assert len({s["active_sha256"] for s in seals}) == 1
            assert all(
                s["last_repair"] == n < s["seal"] == s["last_receipt"] + 1
                for s in seals
            )
            blob = z.read(key + ".npz")
            assert sha256(blob).hexdigest() == m["file"]
            with np.load(BytesIO(blob)) as src:
                data = dict(src)
            w, lab = data["word"], data["lab"]
            # No joined records, real meters, hands or completion flags.
            a = local294(w[4, 294], lab[5, 294])
            b = local295(w[:36, 295], lab[5, 295])
            blank = local294(w[4, 294], (295, 213, 300))
            swapped = local294(w[4, 294], (213, 295, 300))
            seat = packet_check(data, info, addr, prior, i, n)
            margins.extend(appointments(data, info, addr, seat))
            target = seat if seat in OUTSIDE else None
            assert a == target and (b is None) == (target is None)
            assert (b == 294) == (target == 294)
            hidden += blank != target
            changed += swapped != target
            seats[seat] += 1
            answers[target, b] += 1
            rows.append([i, target or 0, a or 0, b or 0, n])
    assert seats == {
        221: 38,
        294: 36,
        292: 35,
        293: 33,
        212: 32,
        295: 29,
        213: 27,
        300: 26,
    }
    assert answers == {
        (None, None): 129,
        (294, 294): 36,
        (221, 221): 25,
        (213, 221): 16,
        (300, -1): 14,
        (300, 221): 12,
        (221, -1): 12,
        (213, -1): 11,
        (221, 300): 1,
    }
    assert (hidden, changed) == (27, 38)
    assert len(margins) == 63 and min(margins) == pytest.approx(
        0.0006893328321043724, abs=1e-13
    )
    published = json.loads((base.HERE / "refresh.json").read_bytes())
    assert published["rows"] == rows and published["minimum_gap"] == min(margins)
    assert sum(row[-1] for row in rows) == 10515
    assert published["scores"] == {
        "writes": 10515,
        "outside": 127,
        "294_correct": 256,
        "295_correct": 190,
        "295_missing": 37,
        "294_no_order_errors": 27,
        "294_changed_order_errors": 38,
    }
