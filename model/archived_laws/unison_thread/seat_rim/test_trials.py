"""Independent checks of three local detectors, random offers and the last repair."""

from collections import Counter
from functools import lru_cache
from hashlib import sha256
from io import BytesIO
from itertools import permutations
import json
from math import asin, erf, log1p, pi, sin, sqrt
from pathlib import Path
from statistics import NormalDist
from zipfile import ZipFile

import numpy as np
from scipy.integrate import quad
from scipy.optimize import bisect

from model.candidate_laws.chime.sphere import _codes
from model.candidate_laws.unison_thread.passage import settle

HERE = Path(__file__).parent
SEED = 1552002
KEY = f"L2-{SEED}"
EDGES = np.array([342, 337, 204, 339, 208, 33, 206, 244, 4, 246, 283, 140, 276])
X = (295, 295, 294, 295, 294, 292, 213, 0, 0, 3, 258, 258, 259)
Y = (294, 292, 213, 293, 300, 212, 221, 3, 64, 2, 259, 270, 257)
SLOTS = (0, 1, 1, 2, 2, 2, 2, 1, 2, 2, 1, 2, 2)
ORDERS = np.argsort(list(permutations(range(3))), axis=1)
DOUBLE = (294, 213, 300, 221)
FIRST = (0, 3, 64, 2)
SECOND = (258, 259, 270, 257)
GROUPS = ((0, 0), (0, 1), (1, 0), (1, 1), (2, 0))


def specification(i):
    panel, remainder = divmod(i, 192)
    axis, remainder = divmod(remainder, 64)
    bit, k = divmod(remainder, 32)
    return [*GROUPS[panel], axis, 2 * bit - 1, k]


@lru_cache
def width(size, arm):
    if size == 2:
        return 0.5, 0.0
    initial = (0.4, 0.6)[size]
    if not arm:
        return 0.75, initial

    def survey(q, k):
        # Integrate the area element, independently of the closed form.
        a = asin(erf(k / sqrt(2)))
        return q**1.5 * quad(lambda x: sin(x) ** 2, 0, a)[0]

    target = survey(0.75, initial)
    k = bisect(lambda v: survey(0.95, v) - target, 0, initial, xtol=1e-15)
    assert 0 < asin(erf(k / sqrt(2))) < pi / 6
    return 0.95, k


def direction(index, axis):
    return 1 if (index & (axis + 1)).bit_count() % 2 else -1


def settings(i, raw):
    size, arm, axis, s, _ = specification(i)
    q, k = width(size, arm)
    chosen = raw.copy()
    # For each selected edge compare the two possible seats directly.
    for j in (0, 2, 7) if axis == 0 else (0, 4, 6, 8, 9):
        a, b = raw[:, j]
        if abs(a - b) / sqrt(2) >= (NormalDist().inv_cdf(q) if j == 0 else k):
            continue
        lower, higher = sorted((X[j], Y[j]))
        if j == 0:
            want_low = True
        elif j in (2, 4, 6):
            want_low = direction(DOUBLE.index(lower), axis) == s
        else:
            # The vacancy takes the smaller share.
            want_low = direction(FIRST.index(higher), axis) == s
        chosen[:, j] = (max(a, b), min(a, b)) if want_low else (min(a, b), max(a, b))
    return chosen


@lru_cache
def original():
    info, tape, hand = settle.read(KEY)
    words = _codes(info).reshape(320, -1, 3).transpose(1, 0, 2)
    draw = np.random.default_rng(SEED)
    raw = draw.integers(7, size=320)
    assert np.array_equal((raw != 0).astype(int) + (raw == 6), info["initial_loads"])
    assert np.array_equal(draw.permutation(320), info["ballots"])
    faces = {}
    for h, (a, b, c) in enumerate(info["faces"]):
        for u, v in ((a, b), (b, c), (c, a)):
            faces.setdefault(tuple(sorted((u, v))), []).append(h)
    i, j = np.array([faces[k] for k in sorted(faces)]).T
    addr = np.full((320, 320), -1)
    addr[i, j] = addr[j, i] = np.arange(480)
    assert np.array_equal(addr[X, Y], EDGES)
    # Opening means on the original settlement, before adding the noise.
    rand = draw.normal(size=(6, 2088))[:, :960].reshape(6, 2, 480)
    mean = tape["lo"][:6] - sqrt(6) * rand[:, 0]
    np.testing.assert_allclose(
        tape["hi"][:6] - sqrt(6) * rand[:, 1], mean, atol=1e-13, rtol=0
    )
    return info, addr, words, hand, tape, mean


def offers(i, d, win, edge):
    _, _, words, _, tape, mean = original()
    stream = np.random.default_rng([SEED, 181, i])
    raw = stream.normal(size=(2, len(EDGES)))
    active = settings(i, raw)
    noise = stream.normal(size=1128)[-480:]
    new = stream.normal(size=(len(win) - 5, 2088))[:, :960].reshape(-1, 2, 480)
    expected = tape["lo"][:5] > tape["hi"][:5]
    expected[4, EDGES] = active[0] > active[1]
    assert np.array_equal(win[:5], expected)
    assert np.array_equal(win[5:], new[:, 0] > new[:, 1])
    h, k = np.where(np.arange(320)[:, None] < tape["lab"][4])
    delta = np.empty(480)

    def gains(w):
        v = w[4, h, k].astype(int)
        return v // 3 % 3 - v // 27

    delta[edge[4, h, k]] = gains(d["word"]) - gains(words)
    # A central gain adds one to the measured trace. All prior rotations agree.
    np.testing.assert_allclose(
        d["close"], mean[5] + delta + sqrt(3) * noise, atol=1e-13, rtol=0
    )
    for j, col in enumerate(("lo", "hi")):
        at_five = mean[4, EDGES] + sqrt(6) * active[j]
        at_six = (mean[5] + delta)[EDGES] + sqrt(6) * new[0, j, EDGES]
        np.testing.assert_allclose(d[col], [at_five, at_six], atol=1e-13, rtol=0)
    return int((raw[0] != active[0]).sum())


def settlement(i, d, n):
    info, addr, w0, h0, tape, _ = original()
    w = d["word"]
    assert n >= 6 and w.shape == (n, 320, 3) and w.max() <= 80
    assert np.array_equal(d["neighbors"], np.sort(info["neighbors"]))
    assert d["slots"].min() >= 0 and d["slots"].max() < 6
    homes = np.arange(320)[None, :, None]
    lab = d["neighbors"][homes, ORDERS[d["slots"]]]
    assert np.array_equal(lab[:5], tape["lab"][:5])
    assert np.array_equal(w[:4], w0[:4])
    assert np.array_equal(d["hand"][:4], h0[:4])
    # On 5 all contacts outside the three trees are unchanged. Each selected
    # edge is followed on its two homes only by other selected edges, or none.
    edge = addr[homes, lab]
    fixed = ~np.isin(edge[4], EDGES)
    assert np.array_equal(w[4][fixed], w0[4][fixed])
    assert np.all(~fixed[:, 1:] | fixed[:, :2])
    assert np.array_equal(lab[4, X, SLOTS], Y) and np.array_equal(lab[4, Y, SLOTS], X)
    win = np.unpackbits(d["winner"], axis=1)
    flips = offers(i, d, win, edge)
    t = np.arange(n)[:, None, None]
    low = homes < lab
    pair = np.empty((n, 480, 2), dtype="u1")
    pair[t, edge, low.astype(int)] = w
    left = pair[:, :, 1]
    a, b = left // 27, left // 9 % 3
    x = (a + b + win) // 2
    y = a + b - x
    assert np.array_equal(left, 27 * a + 9 * b + 3 * x + y)
    assert np.array_equal(pair[:, :, 0], 27 * b + 9 * a + 3 * y + x)
    assert np.count_nonzero((a + b == 2) & (a * b == 0)) == 41
    before = w // 27
    after = w // 3 % 3
    end = after[:, :, 2]
    assert np.array_equal(before[0, :, 0], info["initial_loads"])
    assert np.array_equal(before[1:, :, 0], end[:-1])
    assert np.array_equal(before[:, :, 1:], after[:, :, :2])
    assert np.array_equal(abs(d["hand"]), ((before != after).any(2)) & (end == 1))
    assert (end[:-1].max(1) == 2).all() and (end.min(1) == 0).all()
    assert end[-1].max() == 1 and (end[-1] == 0).sum() == 18
    # Every appointment on 6 follows from these actual closing readings.
    ballot = lab[0]
    load = end[4].astype(int)
    diff = load[:, None] - load[ballot]
    score = (
        diff * np.sign(ballot.astype(int) - homes[0]) * d["close"][edge[0]]
        - abs(diff) / 2
    )
    order = np.take_along_axis(ballot, np.argsort(-score, kind="stable"), axis=1)
    assert np.array_equal(order, lab[5])
    return lab, win[4], end[4], flips


def observed294(words, middle):
    if words[0] // 3 % 3 == 1:
        return None
    if words[1] // 3 % 3 == 1:
        return 221 if middle == 213 else 213
    return 294 if words[2] // 3 % 3 == 2 else 300


def vacancy(words, middle, seats):
    h, p, i, j = seats
    if words[1] // 3 % 3 == 1:
        return j if middle == p else p
    return h if words[2] // 3 % 3 == 0 else i


def seat(win, w, edges, source, sign):
    h = source
    for j in edges:
        x, y, k = X[j], Y[j], SLOTS[j]
        assert w[x, k] // 27 == 1 + sign * (h == x)
        assert w[y, k] // 27 == 1 + sign * (h == y)
        if h in (x, y):
            h = min(x, y) if bool(win[EDGES[j]]) == (sign == 1) else max(x, y)
    return int(h)


def check(i, d, n):
    lab, win, loads, flips = settlement(i, d, n)
    w = d["word"][4]
    # All three decoders use only their own words and the next middle appointment.
    x = observed294(w[294], lab[5, 294, 1])
    y = vacancy(w[0], lab[5, 0, 1], FIRST)
    blank = (observed294(w[294], 213) != x, vacancy(w[0], 3, FIRST) != y)
    payload = vacancy(w[258], lab[5, 258, 1], SECOND)
    blank += (vacancy(w[258], 259, SECOND) != payload,)
    assert lab[0, 258].tolist() == [121, 259, 270] and loads[121] == 1
    assert lab[0, 0].tolist() == [16, 3, 64] and loads[16] == 1
    assert lab[0, 294].tolist() == [295, 213, 300]
    target = seat(win, w, range(7), 295, 1)
    v0 = seat(win, w, range(7, 10), 0, -1)
    v1 = seat(win, w, range(10, 13), 259, -1)
    assert payload == v1
    assert x == (target if target in DOUBLE else None) and y == v0
    for sites, point, sign in (
        (DOUBLE + (295, 292, 293, 212), target, 1),
        (FIRST, v0, -1),
        (SECOND, v1, -1),
    ):
        assert all(loads[h] == 1 + sign * (h == point) for h in sites)
    # On each ambiguous branch both competing appointments score zero.
    _, addr, *_ = original()
    gap = []
    if x == 213:
        gap.append(abs(d["close"][addr[213, 294]] - 0.5))
    if y == 3:
        gap.append(abs(d["close"][addr[0, 3]] - 0.5))
    assert all(v > 0 for v in gap)
    _, _, axis, _, _ = specification(i)
    if x is None:
        score = wrong = 1 if d["lo"][1, 0] > d["hi"][1, 0] else -1
    else:
        answer = direction(DOUBLE.index(x), axis)
        score = answer * direction(FIRST.index(y), axis)
        wrong = answer * direction(FIRST.index(y), (axis + 1) % 3)
    margin = abs(d["close"][addr[258, 259]] - 0.5) if v1 == 259 else None
    assert margin is None or margin > 0
    return x, y, v1, score, wrong, blank, gap, flips, margin


def packets():
    view = HERE / "view"
    meta = json.loads((view / "manifest.json").read_bytes())
    for name, path in (
        ("rim", HERE / "PLAN.md"),
        ("convention", HERE / "CONVENTION.md"),
        ("prior", settle.ROOT / "manifest.json"),
        ("source", settle.ROOT / (KEY + ".npz")),
        ("plan", HERE.parent / "seat_stock/PLAN.md"),
    ):
        assert meta[name] == sha256(path.read_bytes()).hexdigest()
    assert meta["kernel"] == settle.pin()["kernel_sha256"]
    assert meta["collider"] == settle.pin()["collider"]
    np.testing.assert_allclose(
        meta["settings"], [width(*g) for g in GROUPS], atol=2e-15, rtol=0
    )
    keys = [f"{i:03}" for i in range(960)]
    assert list(meta["cases"]) == keys
    assert len({row["full"] for row in meta["cases"].values()}) == 960
    with ZipFile(view / "recordings.zip") as z:
        assert z.namelist() == [k + ".npz" for k in keys]
        for index, k in enumerate(keys):
            row = meta["cases"][k]
            n, seals = row["writes"], row["seals"]
            assert row["setting"] == specification(index) and row["strict"] == 41
            assert [s["receiver"] for s in seals] == [0, 319, 294, 258]
            assert all(
                s["last_repair"] == n < s["last_receipt"] == s["seal"] - 1
                for s in seals
            )
            assert len({s["active_sha256"] for s in seals}) == 1
            payload = z.read(k + ".npz")
            assert sha256(payload).hexdigest() == row["file"]
            with np.load(BytesIO(payload)) as f:
                yield index, dict(f), n


def audit():
    total = 0
    rows = []
    payload_gaps = []
    gaps = []
    scores = np.zeros((5, 3), int)
    evidence = np.zeros(2)
    exchanges = np.zeros(5, int)
    flags = Counter()
    for i, data, n in packets():
        x, y, v1, score, wrong, blank, gap, flips, margin = check(i, data, n)
        total += n
        m, g, axis, s, j = specification(i)
        if margin is not None:
            payload_gaps.append(margin)
        panel = i // 192
        exchanges[panel] += flips
        scores[panel] += np.array([x is not None, score > 0, wrong > 0])
        flag = None
        if m < 2:
            flag = int((score > 0) == bool(g))
            flags[m, flag, v1] += 1
            q, k = width(m, g)
            expected = q * erf(k / sqrt(2)) ** 2
            evidence[0] += log1p(expected * score)
            evidence[1] += log1p(expected * wrong)
        else:
            assert flips == 0
        gaps.extend(gap)
        rows.append(
            dict(
                key=f"{i:03}",
                m=m,
                g=g,
                axis=axis,
                polarity=s,
                replicate=j,
                writes=n,
                zero=y,
                other=x or 0,
                answer=v1,
                score=score,
                control=wrong,
                flag=flag,
                hidden0=int(blank[1]),
                hidden294=int(blank[0]),
                hidden258=int(blank[2]),
            )
        )
    counts = [[[flags[m, f, h] for h in SECOND] for f in (0, 1)] for m in (0, 1)]
    hidden = [sum(r[f"hidden{h}"] for r in rows) for h in (0, 294, 258)]
    return dict(
        total=total,
        hidden=hidden,
        counts=counts,
        scores=scores.tolist(),
        log_e=evidence.tolist(),
        swaps=exchanges.tolist(),
        minimum=min(gaps + payload_gaps),
        payload=[len(payload_gaps), min(payload_gaps)],
        rows=rows,
    )


def test_fresh_preparations_and_reports():
    a = audit()
    assert a["total"] == 38915
    assert a["swaps"] == [140, 157, 178, 239, 0]
    assert a["hidden"] == [241, 179, 250]
    assert a["scores"] == [
        [139, 111, 100],
        [178, 104, 94],
        [142, 117, 96],
        [185, 106, 101],
        [99, 99, 101],
    ]
    np.testing.assert_allclose(
        a["payload"], [250, 0.03698955372466495], rtol=0, atol=1e-13
    )
    assert Counter(row["answer"] for row in a["rows"]) == {
        258: 237,
        259: 250,
        270: 246,
        257: 227,
    }
    published = json.loads((HERE / "results.json").read_bytes())
    assert a["total"] == published["writes"]
    assert a["hidden"] == published["hidden_order_errors"]
    assert a["minimum"] == published["minimum_absolute_margin"]
    assert len(a["rows"]) == published["n"] == 960
    for expected, trial in zip(a["rows"], published["trials"], strict=True):
        assert expected == {k: trial[k] for k in expected}
    np.testing.assert_allclose(
        a["log_e"],
        [published["log_e"], published["wrong_axis_log_e"]],
        atol=1e-11,
        rtol=0,
    )
    for m, p in enumerate(published["comparisons"]):
        assert a["counts"][m] == [p["counts"][key] for key in ("revealed", "withheld")]

    for panel, (m, g) in enumerate(GROUPS):
        section = published["cells"][f"{m},{g}"]
        x = section["all"]
        assert a["scores"][panel] == [
            x["gate"],
            x["same"]["positive"],
            x["crossed"]["positive"],
        ]
        q, k = width(m, g)
        theta = asin(erf(k / sqrt(2)))
        assert theta < pi / 6
        surveyed = 4 * pi * (2 * sqrt(q) * sin(theta)) ** 2
        volume = quad(lambda t: 4 * pi * (2 * sqrt(q)) ** 3 * sin(t) ** 2, 0, theta)[0]
        assert abs(section["parameters"]["area"] - surveyed) < 1e-11
        assert abs(section["parameters"]["volume"] - volume) < 1e-11
