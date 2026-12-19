"""Independent active-echo check from compact receipts. No controller or score reader.

Run as a module with one or more seed numbers for a slower, full root replay.
"""

from collections import defaultdict
from hashlib import sha256
import json
from math import log
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
import pytest

from model.candidate_laws.chime import sphere

HERE = Path(__file__).parent
VIEW = HERE / "view"
SEEDS = range(1771001, 1771007)
OUT = {1: [0, 16, 12, 15, 13, 10, 11, 9, 6], -1: [0, 3, 2, 24, 62, 21, 23, 20, 6]}
BACK = [6, 7, 4, 0]
FACES = sphere.sphere(1).tolist()
# Permanent edge numbers in lexicographic order of the shared primal side.
sides = defaultdict(list)
for h, face in enumerate(FACES):
    for j in range(3):
        sides[tuple(sorted((face[j], face[j - 1])))].append(h)
PAIRS = np.array([sides[side] for side in sorted(sides)])
ID = np.full((80, 80), -1)
ID[tuple(PAIRS.T)] = ID[tuple(PAIRS.T[::-1])] = np.arange(120)
PORTS = np.array([ID[0, [16, 3, 4]], ID[6, [9, 20, 7]]])


def packet(seed):
    manifest = (VIEW / "manifest.json").read_bytes()
    assert (
        sha256(manifest).hexdigest()
        == "19f6dac14ab871dbb97e9faf2cb0292e2d6f03ff9bc75caed02b78e80f289846"
    )
    book = json.loads(manifest)
    assert book["plan"] == sha256((HERE / "PLAN.md").read_bytes()).hexdigest()
    assert list(book["cases"]) == list(map(str, SEEDS))
    r = book["cases"][str(seed)]
    path = VIEW / f"{seed}.npz"
    assert sha256(path.read_bytes()).hexdigest() == r["file"]
    with np.load(path) as z:
        return r, dict(z)


def replay(seed):
    """Run the native alternative legal order, without any endpoint decisions."""
    from model.candidate_laws.unison_thread import law

    if seed in (1781001, 1781002):
        view = HERE / "guard_view"
        meta = (view / "manifest.json").read_bytes()
        assert (
            sha256(meta).hexdigest()
            == "88e5484ed452275b90c7183e833022b60062f5c0492475863c1827f644f629b6"
        )
        guard = json.loads(meta)
        assert (
            guard["guard"] == sha256((HERE / "GUARD_PLAN.md").read_bytes()).hexdigest()
        )
        r = guard["cases"][str(seed)]
        path = view / f"{seed}.npz"
        assert sha256(path.read_bytes()).hexdigest() == r["file"]
        with np.load(path) as data:
            a = dict(data)
    else:
        r, a = packet(seed)
    flips = np.unpackbits(a["mask"], axis=1).astype(bool)
    start = np.random.default_rng
    q = 1 if seed % 2 else -1

    class Opening(np.random.Generator):
        def integers(self, *args, **kwargs):
            values = super().integers(*args, **kwargs)
            assert args == (7,) and kwargs == {"size": 80}
            values[:] = 1
            values[0], values[79] = 3 + 3 * q, 3 - 3 * q
            return values

    def rng(k):
        return Opening(start(k).bit_generator) if k == seed else start(k)

    def frozen(i, order, ids, loads):
        return ("swap", flips[i].copy()) if i < len(flips) else None

    with (
        patch.object(np.random, "default_rng", rng),
        law.versions.active_reads(law.trigger),
    ):
        logbook, tape, book = law.shuttle.simulate(
            1, seed, 0, late=True, offer_order=frozen
        )
    logbook["law"] = "unison_thread"
    book["law"] = np.array("unison_thread")
    digest = sha256(json.dumps(logbook, sort_keys=True, separators=(",", ":")).encode())
    for data in (tape, book):
        for name in sorted(data):
            v = data[name]
            digest.update(str((name, v.shape, v.dtype.str)).encode())
            digest.update(v.tobytes())
    assert digest.hexdigest() == r["full"]
    law.audit(logbook, tape, book)
    for h, seal in zip([0, 79, 6], r["seals"], strict=True):
        info, meters, hand, stamp = law.deliver(logbook, tape, book, h)
        assert stamp == seal
        np.testing.assert_array_equal(hand, a["hand"])
        word = sphere._codes(info).reshape(80, -1, 3).transpose(1, 0, 2)
        np.testing.assert_array_equal(word, a["word"])
        np.testing.assert_array_equal(meters["lab"], a["lab"])
        for k in ("lo", "hi"):
            np.testing.assert_array_equal(meters[k][:, PORTS], a[k])
        np.testing.assert_array_equal(
            np.packbits(meters["lo"] > meters["hi"], axis=-1), a["winner"]
        )
    print(seed, "full and seal digests verified", flush=True)


if __name__ == "__main__":
    for tag in sys.argv[1:]:
        replay(int(tag))


def check_seals(r):
    seals = r["seals"]
    assert [s["receiver"] for s in seals] == [0, 79, 6]
    assert len({s["local_sha256"] for s in seals}) == 3
    assert len({s["active_sha256"] for s in seals}) == 1
    for stamp in seals:
        reached = {stamp["receiver"]}
        depth = 0
        while len(reached) < 80:
            extra = {v for u in reached for v in np.flatnonzero(ID[u] != -1)}
            assert extra - reached
            reached |= extra
            depth += 1
        assert stamp["first"] == 0 and stamp["last_repair"] == r["writes"]
        assert stamp["last_receipt"] == r["writes"] + depth == stamp["seal"] - 1


def check_draws(a, seed, n, c):
    # This is a custody check only. Neither station's timing or bit uses the RNG.
    rng = np.random.default_rng(seed)
    rng.integers(7, size=80)
    ballot = rng.permutation(80)
    by_ballot = np.array(
        [sorted(np.flatnonzero(row >= 0), key=lambda i: -ballot[i]) for row in ID]
    )
    np.testing.assert_array_equal(a["lab"][0], by_ballot)
    # Opening pair, four channels on each of 42 loops, closing noise.
    z = rng.normal(size=(n, 240 + 4 * 42 + 120))[:, :240].reshape(n, 2, 120)
    win = z[:, 0] > z[:, 1]
    mask = np.unpackbits(a["mask"], axis=1).astype(bool)
    assert mask.shape == (c, 120)
    win[:c] ^= mask
    np.testing.assert_array_equal(np.packbits(win, axis=1), a["winner"])
    assert np.isfinite(a["lo"]).all() and np.isfinite(a["hi"]).all()
    measured = a["lo"] - a["hi"]
    np.testing.assert_array_equal(measured > 0, win[:, PORTS])
    root = np.sqrt(6) * (z[:, 0] - z[:, 1])[:, PORTS]
    np.testing.assert_allclose(abs(measured), abs(root), rtol=0, atol=1e-12)
    np.testing.assert_array_equal(
        abs(measured[:, :, 0]) > abs(measured[:, :, 1]),
        abs(root[:, :, 0]) > abs(root[:, :, 1]),
    )
    return win


def check_words(a, win, q, n):
    labels = a["lab"]
    word = a["word"].astype(int)
    assert word.shape == labels.shape == (n, 80, 3) and word.max() <= 80
    assert np.all(np.diff(np.sort(labels.astype(int)), axis=-1) > 0)
    own = np.arange(80)[None, :, None]
    index = ID[own, labels]
    assert index.min() >= 0
    before, other, after, peer = (word // f % 3 for f in (27, 9, 3, 1))
    initial = np.ones(80, int)
    initial[0] += q
    initial[79] -= q
    np.testing.assert_array_equal(before[0, :, 0], initial)
    np.testing.assert_array_equal(before[1:, :, 0], after[:-1, :, -1])
    np.testing.assert_array_equal(before[:, :, 1:], after[:, :, :2])
    assert (after[-1, :, -1] == 1).all()
    assert (np.count_nonzero(after[:-1, :, -1] != 1, axis=1) == 2).all()
    # Test each contact in the frame of both endpoints.
    t = np.arange(n)[:, None, None]
    wins = win[t, index] == (own < labels)
    np.testing.assert_array_equal(after, (before + other + wins) // 2)
    np.testing.assert_array_equal(after + peer, before + other)
    lower = own < labels
    by_edge = np.empty((n, 120), int)
    time = np.broadcast_to(t, index.shape)
    by_edge[time[lower], index[lower]] = word[lower]
    np.testing.assert_array_equal(
        by_edge[time[~lower], index[~lower]],
        (27 * other + 9 * before + 3 * peer + after)[~lower],
    )
    asking = (before != after).any(axis=2) & (after[:, :, -1] == 1)
    np.testing.assert_array_equal(asking, np.abs(a["hand"].astype(int)))


def track(a, c, q):
    """Follow one signed deviation in local slot order, with no clock guesses."""
    w = a["word"][:c]
    lab = a["lab"][:c]
    assert np.all(w[:, 79] == (10 if q > 0 else 70))
    assert np.isin(w, [10, 12, 28, 30, 40, 50, 52, 68, 70]).all()
    current = 0
    line = []
    for i, row in enumerate(w):
        assert row[current, 0] // 27 == 1 + q
        j = 0
        while j < 3:
            code = row[current, j]
            assert code // 27 == 1 + q
            if code // 3 % 3 == 1:
                h = int(lab[i, current, j])
                assert code == (68 if q > 0 else 12)
                (back,) = np.flatnonzero(lab[i, h] == current)
                assert row[h, back] == (52 if q > 0 else 28)
                line.append((i + 1, current, h))
                j = back
                current = h
            j += 1
        assert row[current, 2] // 3 % 3 == 1 + q
        assert a["hand"][i, current] == 0
    assert current == 0
    assert len(line) == (w == 12).sum() + (w == 68).sum()
    return line


def leg(transfers, route, forward):
    """Recognize an ordered nearest-neighbor walk, counting every reflection."""
    assert transfers[0][1] == route[0] and transfers[-1][2] == route[-1]
    pos = 0
    retries = 0
    for i, (t, u, v) in enumerate(transfers):
        assert u == route[pos]
        nxt = route.index(v)
        assert abs(nxt - pos) == 1
        if nxt == 0:
            assert transfers[i + 1] == (t + 1, route[0], route[1])
            retries += 1
        if forward:
            assert nxt > pos or nxt == 0
            if i:
                assert 0 <= t - transfers[i - 1][0] <= 1
        pos = nxt
    if forward:
        assert len(transfers) == len(route) - 1 + 2 * retries
    return retries


def route_policy(a, c, q, mode, line):
    """Which signs were actually forced? Check idle gates as well as moves."""
    nodes = set(BACK).union(*OUT.values())
    along = {
        (min(u, v), max(u, v)): v
        for route in [*OUT.values(), BACK]
        for u, v in zip(route, route[1:])
    }
    assert len(along) == 19 and len(nodes) == 18
    force = np.zeros((c, 120), int)
    for e, (i, j) in enumerate(PAIRS):
        if i in nodes and j in nodes:
            assert (i, j) in along
            if i in (0, 6) or j in (0, 6):
                home = i if i in (0, 6) else j
            elif mode == "forward":
                home = along[i, j]
            else:
                continue
        elif (i in nodes) != (j in nodes):
            home = i if i in nodes else j
        elif j == 79:
            home = i  # reserve carries the opposite charge
        else:
            continue
        force[:, e] = q if home == i else -q
    for t, u, v in line:
        if u in (0, 6):
            force[t - 1, ID[u, v]] = q if v < u else -q
    changed = np.unpackbits(a["mask"], axis=1).astype(bool)
    winner = np.unpackbits(a["winner"][:c], axis=1).astype(bool)
    assert not changed[force == 0].any()
    np.testing.assert_array_equal(winner[force != 0], force[force != 0] > 0)


def timed(a, c, q, wait):
    """Only 0's local journal. Use arrivals from 4 to delimit complete cycles."""
    magnitude = np.abs(a["lo"][:c, 0] - a["hi"][:c, 0])
    assert (magnitude[:, 0] != magnitude[:, 1]).all()
    enter = a["word"][:c, 0] == (52 if q > 0 else 28)
    stop = np.flatnonzero((enter & (a["lab"][:c, 0] == 4)).any(axis=1)) + 1
    assert len(stop) == 48 and stop[-1] == c
    start = np.r_[3, stop[:-1] + 1]
    challenge = np.where(magnitude[start - 2, 0] > magnitude[start - 2, 1], 1, -1)
    duration = stop - start
    guesses = np.where(duration <= wait, challenge, -challenge)
    return list(zip(start, stop, challenge, guesses, strict=True))


def examine(a, c, q, mode, rows):
    forward = mode == "forward"
    wait = 10 if forward else 96
    guesses = timed(a, c, q, wait)
    observed = track(a, c, q)
    route_policy(a, c, q, mode, observed)
    gaps = abs(a["lo"][:c, 1] - a["hi"][:c, 1])
    assert (gaps[:, 0] != gaps[:, 1]).all()
    checkpoints = [
        i + 1
        for i, (_, sender, home) in enumerate(observed)
        if (home == 6 and sender in (9, 20)) or (home == 0 and sender == 4)
    ]
    assert len(checkpoints) == 96 and checkpoints[-1] == len(observed)
    cut = 0
    correct = ignore = 0
    ar = br = clean = 0
    late = []
    for (s, u, x, guess), r, turn, end in zip(
        guesses, rows, checkpoints[::2], checkpoints[1::2], strict=True
    ):
        request = observed[cut:turn]
        response = observed[turn:end]
        cut = end
        a_retry = leg(request, OUT[x], forward)
        b_retry = leg(response, BACK, forward)
        ar += a_retry
        br += b_retry
        receive, source, _ = request[-1]
        send = response[0][0]
        k = 1 if gaps[receive - 1, 0] > gaps[receive - 1, 1] else -1
        assert x == (1 if source == 9 else -1)
        hold = wait if mode != "prompt" and k != x else 0
        assert send == receive + 1 + hold
        assert request[0][0] == s and response[-1][0] == u
        n = len(request) + len(response)
        d = u - s
        assert 1 <= d - hold
        if forward:
            assert n == 11 + 2 * (a_retry + b_retry)
            assert d - hold <= n - 1
            if not a_retry + b_retry:
                clean += 1
                assert d - hold <= 10 and guess == k
            if d - hold > 10:
                late.append(int(s))
        if mode != "prompt":
            assert (guess != k) == (hold == 0 and d > wait)
        correct += int(guess == k)
        ignore += int((1 if d <= wait else -1) == k)
        assert [r["start"], r["stop"], r["x"], r["guess"], r["steps"]] == [
            s,
            u,
            x,
            guess,
            n,
        ]
        b = r["reply"]
        assert [b["receive"], b["send"], b["k"]] == [receive, send, k]
        assert [r["duration"], r["adjusted"], r["retries"], b["retries"]] == [
            d,
            d - hold,
            a_retry,
            b_retry,
        ]
    return correct, ignore, ar, br, clean, len(late)


@pytest.mark.parametrize(
    "seed,mode,expected",
    [
        (1771001, "ordinary", (46, 22, 466, 75, 0, 0)),
        (1771002, "ordinary", (47, 22, 493, 61, 0, 0)),
        (1771003, "prompt", (26, 26, 481, 81, 0, 0)),
        (1771004, "prompt", (26, 25, 447, 95, 0, 0)),
        (1771005, "forward", (41, 26, 60, 76, 12, 16)),
        (1771006, "forward", (43, 25, 32, 19, 19, 8)),
    ],
)
def test_from_transfers(seed, mode, expected):
    q = 1 if seed % 2 else -1
    r, a = packet(seed)
    n, c = r["writes"], r["controlled"]
    assert r["setting"] == [seed, q, mode] and r["strict"] == 1
    assert c < n and c < (1536 if mode == "forward" else 8192)
    check_seals(r)
    win = check_draws(a, seed, n, c)
    check_words(a, win, q, n)
    published = json.loads((HERE / "results.json").read_bytes())[str(seed)]
    assert examine(a, c, q, mode, published["cycles"]) == expected
    hits = expected[0]
    assert published["key"]["correct"] == hits
    score = hits * log(3) - 48 * log(2)
    assert published["key"]["log_e"] == pytest.approx(score)
    if mode != "forward":
        assert (score >= log(1000)) == (mode == "ordinary")
    else:
        assert hits < 48  # registered perfect-control claim fails


def test_wrong_direction_and_mask():
    r, a = packet(1771001)
    c = r["controlled"]
    line = track(a, c, 1)
    broken = line.copy()
    t, u, v = broken[0]
    broken[0] = (t, u, 16 if v == 3 else 3)
    with pytest.raises(AssertionError):
        route_policy(a, c, 1, "ordinary", broken)
    # Even on an idle link a forbidden mask is a departure from the laboratory.
    e = ID[16, 12]
    a["mask"][0, e // 8] ^= 1 << (7 - e % 8)
    with pytest.raises(AssertionError):
        route_policy(a, c, 1, "ordinary", line)
    r["seals"][2]["seal"] -= 1
    with pytest.raises(AssertionError):
        check_seals(r)
