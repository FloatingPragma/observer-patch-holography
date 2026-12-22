"""Full Thread enumeration at the free contact. No replacement for any repair."""

from itertools import product
from pathlib import Path
from unittest.mock import patch
import json
import sys
import numpy as np

from . import receipt, settle as s, blank, free

BOOK = {
    arm + "-" + bits: (2, 1612001, arm)
    for arm in ("pp", "pm", "blank")
    for bits in map("".join, product("01", repeat=3))
}
EDGES = [(164, 232), (164, 244), (244, 247)]
STATIONS = (172, 164, 244, 247)


def pin():
    return dict(
        **blank.pin(),
        relay=s.digest(s.HERE / "RELAY_PLAN.md"),
        original=s.digest(s.HERE / "free.json"),
    )


def one(job, edges=EDGES, *, renew=None):
    key = job[2]
    bits = key.split("-")[1]
    pairs = s.layout(2)[0]
    locations = {tuple(p): i for i, p in enumerate(pairs)}
    original = s.settings

    def through_71(level, arm):
        initial, rank, order = original(level, arm)
        offers = np.pad(order, ((0, 4), (0, 0)))
        for digit, edge in zip(bits, edges, strict=True):
            offers[-1, locations[edge]] = 1 - 2 * int(digit)
        return initial, rank, offers

    with patch.object(s, "settings", through_71):
        return s.one(job, renew=renew)


def generate(repo, dest):
    s.repeat.generate(repo, dest, BOOK, pin(), task=one)


if __name__ == "__main__" and sys.argv[1] == "run":
    generate(*map(Path, sys.argv[2:]))


def verify(
    key, dest, opening, active, *, book=BOOK, plan=pin, edges=EDGES, extended=False
):
    arm, bits = key.split("-")
    info, tape, answers = receipt.delivery(
        key, dest, reveal=True, settings=book, pin=plan
    )
    _, _, words = receipt.observe(key, info, tape, settings=book)
    src = dest / key
    seals = {}
    with np.load(src / "pass.npz") as a, np.load(src / "versions.npz") as b:
        sample = json.loads((src / "home.json").read_bytes()), dict(a), dict(b)
    for home in STATIONS:
        log, meter, sign, seal = s.law.deliver(*sample, home)
        if log != info or seal["receiver"] != home or seal["active_sha256"] != active:
            raise ValueError("unmatched deliveries")
        for name in tape:
            np.testing.assert_array_equal(tape[name], meter[name])
        np.testing.assert_array_equal(answers, sign)
        seals[home] = seal["seal"]
    base, orig, y, original_info = opening
    for attribute in ("ballots", "neighbors", "initial_loads"):
        if info[attribute] != original_info[attribute]:
            raise ValueError("changed preparation")
    np.testing.assert_array_equal(words[:70], orig[:70])
    np.testing.assert_array_equal(answers[:70], y[:70])
    for name in tape:
        np.testing.assert_array_equal(tape[name][:70], base[name][:70])
    peers = tape["lab"]
    np.testing.assert_array_equal(peers[70], base["lab"][70])
    pairs = s.layout(2)[0]
    address = {tuple(p): i for i, p in enumerate(pairs)}
    order = {address[edge]: int(v) for edge, v in zip(edges, bits, strict=True)}
    a, b = base["lo"][70], base["hi"][70]
    swap = np.zeros(len(a), bool)
    for i, v in order.items():
        swap[i] = int(a[i] < b[i]) != v
    np.testing.assert_array_equal(np.where(swap, b, a), tape["lo"][70])
    np.testing.assert_array_equal(np.where(swap, a, b), tape["hi"][70])

    def slot(t, i, j):
        return peers[t - 1, i].tolist().index(j)

    def code(t, i, j):
        return int(words[t - 1, i, slot(t, i, j)])

    trace = [(67, 166, 172), (68, 172, 166), (68, 166, 167), (69, 167, 164)]
    for ix, (t, i, j) in enumerate(trace):
        if (code(t, i, j), code(t, j, i)) != (68, 52):
            raise ValueError("lost probe")
        # Track only through uninterrupted contacts with singles.
        stop = trace[ix + 1][0] if ix + 1 < len(trace) else 71
        last = slot(stop, j, trace[ix + 1][2]) if ix + 1 < len(trace) else 0
        until = words[:, j, :].reshape(-1)[
            3 * (t - 1) + slot(t, j, i) + 1 : 3 * (stop - 1) + last
        ]
        if np.any(until != 70):
            raise ValueError("ambiguous ownership")

    # Forecast the complete local contact past from 70 before reading 71.
    opening_load = orig[69, :, -1] // 3 % 3

    def visits(h):
        def rank(j):
            e = address[min(h, j), max(h, j)]
            gap = int(opening_load[h]) - int(opening_load[j])
            close = float(base["close"][69, e]) * (1 if h < j else -1)
            return (-gap * close + abs(gap) / 2, -original_info["ballots"][j])

        return sorted(original_info["neighbors"][h], key=rank)

    past = set()

    def walk(i, j):
        edge = tuple(sorted((i, j)))
        if edge in past:
            return
        past.add(edge)
        for u, v in ((i, j), (j, i)):
            partners = visits(u)
            np.testing.assert_array_equal(partners, peers[70, u])
            for k in partners[: partners.index(v)]:
                walk(u, k)

    walk(244, 247)
    expected = {(165, 246), (246, 247), (244, 247)}
    if arm == "pp":
        expected.update(EDGES)
    if past != expected or any(
        opening_load[h] != (2 if h == 164 else 1) for e in past for h in e
    ):
        raise ValueError("incomplete causal past")
    hit = (code(71, 244, 247), code(71, 247, 244)) == (68, 52)
    if hit != (arm == "pp" and bits.startswith("011")):
        raise ValueError("different arrival")
    if hit and (abs(answers[70, 244]) != 1 or not s.law.trigger(words[70, 244])):
        raise ValueError("missing report")
    if extended:
        walk(244, visits(244)[-1])
        # Check the reduction used in Arrival.lean, including the unused
        # branch through 167 and the exclusion of a second excess.
        inner = {
            (88, 244),
            (88, 304),
            (164, 232),
            (164, 244),
            (165, 246),
            (232, 304),
            (234, 305),
            (244, 247),
            (246, 247),
            (304, 307),
            (305, 307),
            (305, 316),
        }
        if arm != "pp":
            inner.add((164, 167))
        required = {
            232: [164, 304],
            304: [232, 307, 88],
            88: [304, 244],
            247: [246, 244],
            164: [232, 244, 167] if arm == "pp" else [232, 167, 244],
            244: [164, 247, 88] if arm == "pp" else [247, 88, 164],
        }
        if past != inner or any(visits(i)[: len(v)] != v for i, v in required.items()):
            raise ValueError("unexpected contact order")
        homes = sorted({h for p in past for h in p})
        if 164 not in homes or any(
            opening_load[h] != (2 if h == 164 else 1) for h in homes
        ):
            raise ValueError("interference")
        seen = []
        for i, j in sorted(past):
            left, right = code(71, i, j), code(71, j, i)
            if (left, right) == (68, 52):
                seen.append((i, j))
            elif (left, right) == (52, 68):
                seen.append((j, i))
            elif (left, right) not in ((40, 40), (50, 70), (70, 50)):
                raise ValueError("unexpected comparison")
        # Edge number order is unrelated to time. Follow the unique excess,
        # checking local slot order at every continuation.
        path = []
        owner = 164
        previous = -1
        while seen:
            outgoing = [p for p in seen if p[0] == owner and slot(71, *p) > previous]
            if len(outgoing) != 1:
                raise ValueError("nonunique transfer history", key)
            i, j = outgoing[0]
            path.append((i, j))
            seen.remove((i, j))
            owner, previous = j, slot(71, j, i)
        return dict(
            hit=hit,
            past=sorted(past),
            seals=seals,
            transfers=path,
            sign=int(answers[70, 244]),
            words=words[70, 244].tolist(),
            receipt=code(71, 247, 244),
        )
    return dict(
        hit=hit,
        past=sorted(past),
        seals=seals,
        local={
            h: [peers[70, h].tolist(), words[70, h].tolist(), int(answers[70, h])]
            for h in STATIONS
        },
    )


def prefixes(raw, off):
    free.provenance(raw, off)
    source = {}
    for arm in ("pp", "pm", "blank"):
        options = dict(settings=blank.BOOK, pin=blank.pin) if arm == "blank" else {}
        root = off if options else raw
        name = "L2-" + arm
        info, tape, y = receipt.delivery(name, root, reveal=True, **options)
        _, _, words = receipt.observe(
            name, info, tape, settings=blank.BOOK if options else s.BOOK
        )
        source[arm] = tape, words, y, info
    return source


def report(raw, off, dest):
    source = prefixes(raw, off)
    manifest = receipt.manifest(dest, book=BOOK, pin=pin)
    records = {}
    for key in BOOK:
        records[key] = verify(
            key,
            dest,
            source[key.split("-")[0]],
            manifest[key]["seals"][0]["active_sha256"],
        )
    return dict(
        manifest=json.loads((dest / "manifest.json").read_bytes()), records=records
    )


if __name__ == "__main__" and sys.argv[1] == "read":
    print(json.dumps(report(*map(Path, sys.argv[2:])), indent=1, allow_nan=False))
