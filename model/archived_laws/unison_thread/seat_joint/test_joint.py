"""Independent replay checks of the two feeder contacts and the 242 reading."""

from collections import Counter
from hashlib import sha256
from io import BytesIO
from itertools import product
import json
from math import erf, log, pi, sqrt
from pathlib import Path
from statistics import NormalDist
from zipfile import ZipFile

import numpy as np

from model.candidate_laws.unison_thread.seat_rim import test_trials as ref
from model.candidate_laws.unison_thread.seat_rim.test_replication import distance

HERE = Path(__file__).parent
VIEW = HERE / "view"
CELLS = list(product(range(2), range(2), (-1, 1), *([range(2)] * 5)))
EDGES = (314, 168, 308, 310)
NORMAL = NormalDist()


def check_history(i, p, n):
    info, address, prior, hand, tape, means = ref.original()
    w = p["word"]
    assert w.shape == (n, 320, 3) and n >= 4 and w.max() <= 80
    assert np.array_equal(p["neighbors"], np.sort(info["neighbors"]))
    assert 0 <= p["slots"].min() <= p["slots"].max() < 6
    home = np.arange(320)[None, :, None]
    lab = p["neighbors"][home, ref.ORDERS[p["slots"]]]
    assert np.array_equal(lab[:3], tape["lab"][:3])
    assert np.array_equal(w[:2], prior[:2])
    assert np.array_equal(p["hand"][:2], hand[:2])
    if i == 0:
        assert np.array_equal(w, prior)
        assert np.array_equal(lab, tape["lab"])
        assert np.array_equal(p["hand"], hand)
    edge = address[home, lab]
    if not 8 <= i < 200:
        # On the paired preparations even the tag leaves its original load
        # comparison unchanged. Only the two terminal feeders and 310 may vary.
        fixed = ~np.isin(edge[2], EDGES[1:])
        assert np.array_equal(w[2][fixed], prior[2][fixed])
    win = np.unpackbits(p["winner"], axis=1)
    t = np.arange(n)[:, None, None]
    # Match both endpoints at each edge, including all appointments in the tail.
    paired = np.empty((n, 480, 2), dtype="u1")
    paired[t, edge, (home > lab).astype(int)] = w
    low, high = paired.transpose(2, 0, 1)
    a, b = low // 27, high // 27
    x = (a + b + win) // 2
    y = a + b - x
    assert np.array_equal(low, 27 * a + 9 * b + 3 * x + y)
    assert np.array_equal(high, 27 * b + 9 * a + 3 * y + x)
    assert np.count_nonzero((a + b == 2) & (a != b)) == 41
    before, after = w // 27, w // 3 % 3
    end = after[:, :, 2]
    assert np.array_equal(before[0, :, 0], info["initial_loads"])
    assert np.array_equal(before[:, :, 1:], after[:, :, :2])
    assert np.array_equal(before[1:, :, 0], end[:-1])
    assert np.array_equal(abs(p["hand"]), (before != after).any(2) & (end == 1))
    assert (end[:-1].max(1) == 2).all() and (end.min(1) == 0).all()
    assert end[-1].max() == 1 and (end[-1] == 0).sum() == 18

    # The transport preceding 3 is identical. The new central gain is the
    # only change to the centre of each closing meter and next opening.
    u, v = np.where(home[0] < lab[2])
    original = prior[2, u, v].astype(int)
    centre = means[3] + x[2].astype(int) - a[2]
    centre[edge[2, u, v]] -= original // 3 % 3 - original // 27
    pairs, noise = draws(i, n)
    assert np.array_equal(win, pairs[:, 0] > pairs[:, 1])
    np.testing.assert_allclose(p["close"], centre + sqrt(3) * noise, rtol=0, atol=2e-13)
    for j, col in enumerate(("lo", "hi")):
        expect = np.stack((means[2], centre)) + sqrt(6) * pairs[2:4, j]
        np.testing.assert_allclose(p[col], expect, rtol=0, atol=5e-13)
    # Read the complete next order using the measured close and original
    # ballot as a tie-break. No loading assignments inferred from the label.
    ballot = lab[0]
    load = end[2].astype(int)
    gap = load[:, None] - load[ballot]
    priority = (
        gap * np.sign(ballot.astype(int) - home[0]) * p["close"][edge[0]] - abs(gap) / 2
    )
    order = np.take_along_axis(ballot, np.argsort(-priority, kind="stable"), axis=1)
    assert np.array_equal(order, lab[3])
    return lab, win[2], end[2]


def observe(i, p, n):
    lab, win, loads = check_history(i, p, n)
    assert lab[2, 105].tolist() == [110, 242, 107]
    assert lab[2, 107].tolist() == [106, 104, 105]
    assert lab[2, [242, 104], 2].tolist() == [105, 107]
    assert lab[0, 242].tolist() == [243, 105, 254]
    assert ref.original()[1][
        [106, 105, 104, 105], [107, 242, 107, 107]
    ].tolist() == list(EDGES)
    # Two independently readable endpoint comparisons. The winner remains
    # visible even if both operands are equal.
    w = p["word"][2]
    word = int(w[105, 2])
    back = int(w[107, 2])
    a, b = word // 27, word // 9 % 3
    j = word // 3 % 3 - a
    assert (back // 27, back // 9 % 3, back // 3 % 3 - b) == (b, a, -j)
    tag, left, right, final = map(int, win[list(EDGES)])
    eligible = all(c // 27 + c // 9 % 3 == 1 for c in w[[105, 107], 1])
    clock = bool(eligible and loads[243] == loads[254] == 1)
    mark = bool(w[242, 2] // 3 % 3 == 1 and lab[3, 242, 1] == 105)
    sham = bool(w[242, 2] // 3 % 3 == 1 and lab[0, 242, 1] == 105)
    if eligible:
        assert (a, b) == (left, 1 - right)
        assert (j == 1) == (not a and b and final)
        assert (j == -1) == (a and not b and not final)
        outside = np.delete(loads, [105, 107, 242, 104])
        assert outside.max() == 2 and outside.min() == 0
    if clock:
        if a == 0 and j == 0:
            assert p["close"][168] != -0.5
        assert mark == (j == 1)
    if not 8 <= i < 200:
        assert clock and w[105, 0] == w[107, 0] == 40
        assert w[242, 1] // 3 % 3 == w[104, 1] // 3 % 3 == 0
    close = float(p["close"][310])
    opening = float(p["lo"][1, 310] + p["hi"][1, 310]) / 2
    if i >= 200:
        m, g, h, gate, *bits = CELLS[i - 200]
        q, k = ref.width(m, g)
        assert bits == [tag, left, right, final]
        assert bool(gate) == (
            abs(p["lo"][0, 314] - p["hi"][0, 314])
            < sqrt(12) * NORMAL.inv_cdf((1 + q) / 2)
        )
    return dict(
        index=i,
        writes=n,
        eligible=eligible,
        clock=clock,
        mark=mark,
        sham=sham,
        middle=int(lab[3, 242, 1]),
        margin=abs(p["close"][168] + 0.5),
        totals=[int(c // 27 + c // 9 % 3) for c in w[[105, 107], 1]],
        others=loads[[243, 254]].tolist(),
        word=word,
        gain=j,
        tag=tag,
        a=a,
        b=b,
        final=final,
        close=close,
        opening=opening,
    )


def draws(i, n):
    rng = np.random.default_rng(ref.SEED)
    rng.integers(7, size=320)
    rng.permutation(320)
    raw = rng.standard_normal((n, 2088))
    if 8 <= i < 200:
        fresh = np.random.default_rng([ref.SEED, 185, i - 8])
        raw[2:] = fresh.standard_normal((n - 2, 2088))
    pairs = raw[:, :960].reshape(n, 2, 480)
    if i < 8:
        for bit, e in enumerate(EDGES[1:]):
            if i & (1 << bit):
                pairs[2, :, e] = pairs[2, ::-1, e].copy()
    if i >= 200:
        m, g, h, gate, *bits = CELLS[i - 200]
        q, k = ref.width(m, g)
        original = np.random.default_rng([ref.SEED, 186, i - 200]).standard_normal(
            (2, 4)
        )
        # Each column gives a choice at the smaller address. The sign of
        # the preference at 104 must be reversed to favour 107.
        preferences = [0, h, -h * (2 * g - 1) * gate, 0]
        for j, e in enumerate(EDGES):
            u, v = original[:, j]
            r = NORMAL.cdf((u - v) / sqrt(2))
            if j == 0:
                p = r * q if gate else q + r * (1 - q)
                z = (2 * bits[j] - 1) * NORMAL.inv_cdf(0.5 + 0.5 * p)
                assert (abs(z) < NORMAL.inv_cdf(0.5 + 0.5 * q)) == bool(gate)
            else:
                desired = preferences[j]
                cut = NORMAL.cdf(-desired * k)
                pos = cut + (1 - cut) * r if bits[j] else cut * r
                z = NORMAL.inv_cdf(pos)
                if abs(z) < k and z * desired < 0:
                    z = -z
            assert (z > 0) == bool(bits[j])
            shift = (z - (u - v) / sqrt(2)) / sqrt(2)
            pairs[2, :, e] = u + shift, v - shift
    return pairs, raw[2, -480:]


def packets():
    meta = json.loads((VIEW / "manifest.json").read_bytes())
    for name, file in (("joint", "PLAN.md"), ("admission", "ADMISSION.md")):
        assert meta[name] == sha256((HERE / file).read_bytes()).hexdigest()
    earlier = json.loads((HERE.parent / "seat_rim/view/manifest.json").read_bytes())
    for name in (
        "kernel",
        "collider",
        "source",
        "prior",
        "settings",
        "rim",
        "convention",
    ):
        assert meta[name] == earlier[name]
    keys = [f"{i:03}" for i in range(456)]
    assert list(meta["cases"]) == keys
    assert len({r["full"] for r in meta["cases"].values()}) == 456
    homes = [0, 319, 105, 107, 242]
    delays = {h: distance(ref.original()[0]["neighbors"], h) for h in homes}
    with ZipFile(VIEW / "recordings.zip") as z:
        assert z.namelist() == [k + ".npz" for k in keys]
        for i, k in enumerate(keys):
            row = meta["cases"][k]
            spec = (
                ["mask", i]
                if i < 8
                else ["fresh", i - 8]
                if i < 200
                else ["cell", i - 200, *CELLS[i - 200]]
            )
            assert row["setting"] == spec and row["strict"] == 41
            n = row["writes"]
            seals = row["seals"]
            assert [r["receiver"] for r in seals] == homes
            assert len({s["active_sha256"] for s in seals}) == 1
            if not i:
                assert seals[:2] == ref.settle.cases(ref.settle.ROOT)[ref.KEY]["seals"]
            for s in seals:
                assert s["first"] == 0 and s["last_repair"] == n
                assert n + delays[s["receiver"]] == s["last_receipt"] == s["seal"] - 1
                assert (
                    len(bytes.fromhex(s["active_sha256"]))
                    == len(bytes.fromhex(s["local_sha256"]))
                    == 32
                )
            payload = z.read(k + ".npz")
            assert sha256(payload).hexdigest() == row["file"]
            with np.load(BytesIO(payload)) as f:
                yield i, dict(f), n


def weight(c):
    m, g, h, gate, tag, left, right, final = c
    q, k = ref.width(m, g)
    # Per size. Four fair signs (arm, h, 314, 310), and three other inputs.
    a = NORMAL.cdf((2 * left - 1) * h * k)
    b = NORMAL.cdf((1 - 2 * right) * h * (2 * g - 1) * gate * k)
    return (q if gate else 1 - q) * a * b / 16


def agree(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=1e-11)


def survey(m, cells, masks, report):
    part = report["surveys"][m]
    mass = np.array([weight(c) for c in CELLS if c[0] == m])
    a, b, tag, j, mark, word = [
        np.array([r[k] for r in cells])
        for k in ("a", "b", "tag", "gain", "mark", "word")
    ]
    agree(mass.sum(), 1)
    for arm, key in enumerate(("reference", "test")):
        sl = slice(64 * arm, 64 * (arm + 1))
        w = 2 * mass[sl]
        q, k = ref.width(m, arm)
        d = erf(k / sqrt(2))
        product = (2 * a[sl] - 1) * (2 * b[sl] - 1)
        agree(
            [
                w.sum(),
                w @ product,
                product.mean(),
                w @ ((2 * a[sl] - 1) * (2 * tag[sl] - 1)),
            ],
            [1, (2 * arm - 1) * q * d * d, 0, 0],
        )
        agree(part[key]["observed"], w @ product)
        for side, h in enumerate((-1, 1)):
            start = arm * 64 + side * 32 + 16
            opened = slice(start, start + 16)
            counts = np.bincount(
                2 * tag[opened] + b[opened], weights=mass[opened], minlength=4
            )
            agree(counts.sum(), q / 4)
            agree(counts / counts.sum(), part[key]["profiles"][side])
            agree(
                counts / counts.sum(),
                [(1 + (2 * v - 1) * h * (2 * arm - 1) * d) / 4 for v in (0, 1, 0, 1)],
            )

    probabilities = [mass @ (word == symbol) for symbol in (0, 40, 10, 12, 28, 30)]
    agree(part["probabilities"], probabilities)
    f = mass @ (a == b)
    move = mass @ j**2
    hit = mass @ mark
    agree([f, move, hit], [part["f"], part["move"], part["mark"]])
    dk = (f - 0.5) * log(2)
    agree(
        [part["delta_K"], -2 * log(2) * (move - 0.25), -4 * log(2) * (hit - 0.125)],
        [dk] * 3,
    )
    entropy = -sum(p * log(p) for p in probabilities) - 2.5 * log(2)
    agree(
        [part["delta_entropy"], part["deficit"], part["price"]],
        [entropy, -entropy - dk, log(2) / (64 * pi)],
    )
    assert 0 < -entropy - dk < dk
    for column, field in (("close", "close"), ("next_open", "opening")):
        baseline = np.mean([r[field] ** 2 for r in masks])
        change = mass @ np.array([r[field] ** 2 for r in cells]) - baseline
        agree([change, part["delta_meter_squared"][column]], [move - 0.25] * 2)


def test_native_contact():
    rows = [observe(*entry) for entry in packets()]
    report = json.loads((HERE / "results.json").read_bytes())
    assert report["writes"] == sum(r["writes"] for r in rows) == 14711
    assert report["total"] == len(rows) == 456
    for i, (r, line) in enumerate(zip(rows, report["trials"], strict=True)):
        assert line["key"] == f"{i:03}"
        for key in (
            "writes",
            "eligible",
            "totals",
            "others",
            "middle",
            "margin",
            "word",
            "a",
            "b",
            "gain",
            "close",
        ):
            assert r[key] == line[key]
        for key, public in (
            ("clock", "protected"),
            ("mark", "remote"),
            ("sham", "frozen"),
            ("tag", "first"),
            ("final", "winner"),
            ("opening", "next_open"),
        ):
            assert r[key] == line[public]
        assert line["received"] == (r["gain"] == 1)
        if i >= 200:
            agree(weight(CELLS[i - 200]), line["weight"])

    masks, fresh, cells = rows[:8], rows[8:200], rows[200:]
    assert len({(r["word"], r["final"]) for r in masks}) == 8
    assert Counter(r["word"] for r in masks) == {
        0: 2,
        40: 2,
        10: 1,
        12: 1,
        28: 1,
        30: 1,
    }
    for group, section in ((masks, "masks"), (fresh, "fresh"), (cells, "cells")):
        stats = report[section]
        eligible = [r for r in group if r["eligible"]]
        protected = [r for r in group if r["clock"]]
        assert stats["eligible"] == len(eligible)
        assert stats["protected"] == len(protected)
        assert stats["detected"] == sum(r["mark"] for r in protected)
        assert stats["frozen_errors"] == sum(
            r["sham"] != (r["gain"] == 1) for r in protected
        )
        for label, subset in (
            ("misses", protected),
            ("eligible_errors", eligible),
            ("all_errors", group),
        ):
            assert stats[label] == sum(r["mark"] != (r["gain"] == 1) for r in subset)
    assert [
        report["fresh"][k]
        for k in (
            "eligible",
            "protected",
            "detected",
            "all_errors",
            "eligible_errors",
            "misses",
            "frozen_errors",
        )
    ] == [17, 13, 1, 85, 2, 0, 5]
    for column, field in (("close", "close"), ("next_open", "opening")):
        paired = masks + cells
        agree(np.ptp([r[field] - r["gain"] for r in paired]), 0)
        agree(np.ptp([r[field] for r in paired]), 2)
        biased = np.mean([r[field] ** 2 for r in masks if r["final"]])
        baseline = np.mean([r[field] ** 2 for r in masks])
        agree(baseline, report["baseline"][column])
        agree(biased - baseline, report["biased_winner_change"][column])
        assert abs(biased - baseline) > 0.001
    for m in (0, 1):
        survey(m, cells[m * 128 : (m + 1) * 128], masks, report)


def test_identical_words_are_not_interchangeable():
    # Compare actual recordings under masks differing only at the last
    # contact. The local reading at 110 is an exploratory comparison.
    samples = {}
    for i, p, n in packets():
        if i >= 8:
            break
        if i in (0, 3, 4, 7):
            samples[i] = p
    for i in (0, 3):
        a, b = samples[i], samples[i + 4]
        for k in ("word", "slots", "close"):
            assert np.array_equal(a[k], b[k])
        flips = np.unpackbits(a["winner"] ^ b["winner"], axis=1)
        assert np.argwhere(flips).tolist() == [[2, 310]]
        with np.testing.assert_raises(AssertionError):
            check_history(i, b, len(b["word"]))
    a, b = samples[0], samples[4]
    assert np.argwhere(a["hand"] != b["hand"]).tolist() == [[3, 110]]
    assert (a["hand"][3, 110], b["hand"][3, 110]) == (-1, 1)
    assert np.array_equal(samples[3]["hand"], samples[7]["hand"])
