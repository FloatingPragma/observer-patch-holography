"""Conditional support of changes to the three local offers after a close.

Screen all local order permutations compatible with unchanged priorities.
This is a bound on the native update, with no altered simulator or fitted ray.
"""

from base64 import b64decode, b64encode
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
import sys

import numpy as np

from ...unison_loom.reader import layout
from .. import law
from ..clock_past import certify, order
from ..clock_past.fresh import packet
from ..receipt_ring.read import distances
from . import run

check = certify.check
P = np.array(list(permutations(range(3))))
FILE = run.HERE / "support.json"
WRITES = sorted(
    {t for first, _, _, last in run.CASES.values() for t in range(first, last + 1)}
)


def delivery(root, key, case):
    """Recover both delivered copies, keeping only the prefix under test."""
    files = root / key
    check(
        case["files"]
        == {k: packet.digest(files / k) for k in packet.settle.run.booking.FILES},
        "archive changed",
    )
    log = json.loads((files / "home.json").read_bytes())
    with np.load(files / "pass.npz") as a, np.load(files / "versions.npz") as b:
        sample = log, dict(a), dict(b)
    law.audit(*sample)
    first = None
    for i, h in enumerate((0, 1279)):
        header, tape, sign, seal = law.deliver(*sample, h)
        check(
            seal == case["seals"][i] and h == seal["receiver"] and "seed" not in header,
            "seal",
        )
        if first is None:
            first = header, tape, sign, seal
        else:
            check(
                first[0] == header
                and first[3]["active_sha256"] == seal["active_sha256"],
                "delivery",
            )
            for k in tape:
                np.testing.assert_array_equal(first[1][k], tape[k])
            np.testing.assert_array_equal(first[2], sign)
    n = max(WRITES)
    check(header["passes"] == case["writes"] >= n, "short record")
    return dict(
        words=order.sphere._codes(header)
        .reshape(1280, -1, 3)
        .transpose(1, 0, 2)[:n]
        .copy(),
        sign=sign[:n].copy(),
        **{k: v[:n].copy() for k, v in tape.items()},
    )


def orders(fixed):
    """Retain the relative order of every pair of immutable priorities."""
    valid = np.ones((len(fixed), len(P)), bool)
    for j in range(3):
        for i in range(j):
            a, b = P[:, i], P[:, j]
            valid &= ~((a > b) & fixed[:, a] & fixed[:, b])
    return valid


def interval(peer, twin, words, lower_wins, offered, fixed, low, high):
    """Outer interval per incoming endpoint. Never require independent inputs."""
    allowed = orders(fixed)
    sites, p = np.where(allowed)
    slot = P[p]
    row = sites[:, None], slot
    other = twin[row]
    wins = (lower_wins ^ (peer < np.arange(len(peer))[:, None]))[row]
    lower = (wins & ~offered[row]).astype(int)
    upper = (wins | offered[row]).astype(int)
    start = np.zeros_like(peer, dtype=int)
    end = start + 2
    while True:
        x, y = low[sites], high[sites]
        bottom, top = np.full_like(start, 2), np.zeros_like(end)
        for j in range(3):
            pos = sites, slot[:, j]
            np.minimum.at(bottom, pos, x)
            np.maximum.at(top, pos, y)
            x = (x + start.ravel()[other[:, j]] + lower[:, j]) // 2
            y = (y + end.ravel()[other[:, j]] + upper[:, j]) // 2
        check(
            np.all((start <= bottom) & (bottom <= top) & (top <= end)),
            "non-nested bounds",
        )
        if np.array_equal(bottom, start) and np.array_equal(top, end):
            break
        start, end = bottom, top
    lo, hi = np.full_like(low, 2), np.zeros_like(high)
    np.minimum.at(lo, sites, x)
    np.maximum.at(hi, sites, y)
    code = words.astype(int)
    a, b, c = code // 27, code // 9 % 3, code // 3 % 3
    check(
        np.all((start <= a) & (a <= end))
        and np.all((lo <= c[:, -1]) & (c[:, -1] <= hi)),
        "excluded baseline",
    )
    check(
        np.array_equal(
            c, (a + b + (lower_wins ^ (peer < np.arange(len(peer))[:, None]))) // 2
        ),
        "opening disagrees with word",
    )
    changed = start != end
    edge = changed | changed.ravel()[twin] | (offered & ((a + b) % 2 == 1))
    local = (allowed.sum(axis=1) > 1) | edge.any(axis=1)
    return lo, hi, edge, local


def hand_support(initial, peer, swapped):
    """Ignore order and direction within each possible swap component."""
    active = initial
    while True:
        nxt = active | (swapped & active[peer]).any(axis=1)
        if np.array_equal(nxt, active):
            return active
        active = nxt


def support(info, data, coins, first, home, last):
    """All three offers may be different at every write first..last."""
    mesh = layout(info)
    faces = np.array(info["faces"])
    near = np.array(info["neighbors"])
    edges = mesh.pair
    left, right = edges.T
    index = np.full((mesh.n, mesh.n), -1, int)
    index[left, right] = index[right, left] = np.arange(len(edges))
    sites = np.arange(mesh.n)[:, None]
    field = np.zeros(len(edges), bool)
    hand = roots = np.zeros(mesh.n, bool)
    low = high = data["words"][first - 1, :, 0].astype(int) // 27
    for t in range(first, last + 1):
        peer, code = data["labels"][t - 1], data["words"][t - 1].astype(int)
        ids = index[sites, peer]
        check((ids >= 0).all(), "non-neighbor")
        twin = peer.astype(int) * 3 + (peer[peer] == sites[:, :, None]).argmax(axis=2)
        source = (sites == home) | (peer == home)
        fixed = (
            (low == high)[:, None]
            & (low[peer] == high[peer])
            & (~field[ids] | (low[:, None] == low[peer]))
        )
        low, high, pair, local = interval(
            peer, twin, code, coins[t][ids], source, fixed, low, high
        )
        vacancies = int((high == 0).sum())
        doubles = int((low == 2).sum())
        check(vacancies and doubles, "global consent might change")
        gain = np.zeros_like(field)
        gain[ids] = pair
        opened = (edges == home).any(axis=1) | field
        swap = np.isin(code, [12, 28, 52, 68]) | pair
        hand = hand_support(hand | local | opened[ids].any(axis=1), peer, swap)
        sign = local | (hand & (data["sign"][t - 1] != 0))
        hand = hand & (local | (data["sign"][t - 1] == 0))
        rings = np.zeros(mesh.corners, bool)
        after = field | gain
        for sites_on_ring, seams, _ in mesh.rings:
            touched = field[seams].any(axis=1)
            rings[sites_on_ring] = touched
            after[seams[touched]] = True
        field = after
        readings = (
            local
            | sign
            | opened[ids].any(axis=1)
            | field[ids].any(axis=1)
            | rings[faces].any(axis=1)
        )
        roots = roots | roots[near].any(axis=1) | readings
        yield (
            t,
            dict(
                words=local,
                sign=sign,
                opening=opened,
                close=field,
                rate=rings,
                roots=roots,
                readings=readings,
                gain=gain,
                vacancies=vacancies,
                doubles=doubles,
            ),
        )


def actual(t, masks, base, arm):
    """Test exclusions on each physical address, allowing shifted hand draws."""
    k = t - 1
    for name, key in (
        ("lo", "opening"),
        ("hi", "opening"),
        ("rate", "rate"),
        ("close", "close"),
        ("lab", "words"),
        ("words", "words"),
    ):
        same = ~masks[key]
        np.testing.assert_array_equal(base[name][k, same], arm[name][k, same])
    x, y = base["sign"][k], arm["sign"][k]
    ask = x != 0
    other = y != 0
    check(not ((ask != other) & ~masks["words"]).any(), "unexplained trigger")

    def rank(record):
        return np.count_nonzero(record["sign"][:k]) + np.cumsum(record["sign"][k] != 0)

    shifted = (rank(base) != rank(arm)) & ask & other
    outside = (x != y) & ~masks["sign"]
    check(not (outside & ~shifted).any(), "unexplained sign")
    return int(outside.sum())


def report(root=None, arms=None):
    info, data = packet.load()
    certify.mates(data["labels"], data["words"], data["sign"])
    folder = packet.HERE / "view"
    case = packet.settle.cases(folder, packet.BOOK)[packet.KEY]
    pairs = json.loads((packet.HERE / "four.json").read_bytes())
    check(pairs["source"] == packet.digest(folder / "order.npz"), "wrong witness")
    if root is not None:
        check(
            packet.digest(root / "manifest.json")
            == packet.digest(folder / "manifest.json"),
            "baseline",
        )
        base = delivery(root, packet.KEY, case)
        for key in ("words", "sign", "lab"):
            np.testing.assert_array_equal(
                base[key], data["labels" if key == "lab" else key][: max(WRITES)]
            )
        winner = base["lo"] > base["hi"]
        packed = b64encode(np.packbits(winner[np.array(WRITES) - 1])).decode()
    else:
        packed = json.loads(FILE.read_bytes())["lower_wins"]
    raw = b64decode(packed, validate=True)
    rows = np.unpackbits(np.frombuffer(raw, dtype="u1")).reshape(len(WRITES), -1)
    check(rows.shape[1] == 1920, "winner width")
    coins = dict(zip(WRITES, rows.astype(bool), strict=True))
    out = dict(
        source=pairs["source"],
        active=case["seals"][0]["active_sha256"],
        writes=WRITES,
        lower_wins=packed,
        winner_sha256=sha256(raw).hexdigest(),
        cases={},
    )
    if arms is not None:
        check(root is not None, "also supply baseline")
        meta = json.loads((arms / "manifest.json").read_bytes())
        check(all(meta[k] == v for k, v in run.pin().items()), "wrong arm manifest")
    for (name, (first, home, peer, last)), p in zip(
        run.CASES.items(), pairs["pairs"], strict=True
    ):
        target = 1279 - home
        check(p["first"] == [first - 1, home] and p["second"] == [last, target], "pair")
        hops = distances(info["neighbors"], target)
        distance = np.array([hops[i] for i in range(len(hops))])
        if arms is not None:
            key = run.BASE + "-" + name
            trial = meta["cases"][key]
            check(trial["swaps"] == [[first, home, peer]], "wrong preparation")
            arm = delivery(arms, key, trial)
            for k in base:
                np.testing.assert_array_equal(arm[k][: first - 1], base[k][: first - 1])
            bad = 0
        history = []
        for t, masks in support(info, data, coins, first, home, last):
            if arms is not None:
                bad += actual(t, masks, base, arm)
            history.append(
                [
                    t,
                    int(distance[masks["roots"]].min()),
                    int(masks["roots"].sum()),
                    int(masks["gain"].sum()),
                    masks["vacancies"],
                    masks["doubles"],
                ]
            )
        out["cases"][name] = dict(
            source=p["first"], target=p["second"], contact=p["forward"], history=history
        )
        if arms is not None:
            print(
                name,
                "all supports checked, shifted sign changes outside addressed support",
                bad,
                file=sys.stderr,
            )
    return out


if __name__ == "__main__":
    print(json.dumps(report(*map(Path, sys.argv[1:])), indent=1))
