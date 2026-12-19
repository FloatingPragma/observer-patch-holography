"""Random openings and first uninterrupted returns of both signs."""

import sys
import json
from pathlib import Path
import numpy as np
from ..passage import settle as original
from . import settle as s, read, travel

BOOK = ([(2, 1632000 + i) for i in range(1, 9)], s.HERE / "ORDINARY_PLAN.md")


if __name__ == "__main__" and sys.argv[1] == "run":
    original.generate(*map(Path, sys.argv[2:]), BOOK)


def load(root, key, record):
    base = root / key
    if record["files"] != {f: s.digest(base / f) for f in s.run.booking.FILES}:
        raise ValueError("wrong files")
    with np.load(base / "pass.npz") as x, np.load(base / "versions.npz") as y:
        sample = json.loads((base / "home.json").read_bytes()), dict(x), dict(y)
    log = sample[0]
    if (key.split("-")[1], record["writes"], record["strict"]) != (
        str(log["seed"]),
        log["passes"],
        log["strict_repairs"],
    ):
        raise ValueError("wrong run")
    if record["seals"] != s.run.check_copies(*sample):
        raise ValueError("wrong seals")
    return sample


def contacts(info, tape):
    n = len(info["faces"])
    w = s.sphere._codes(info).reshape(n, -1, 3).transpose(1, 0, 2).astype(int)
    peers = tape["lab"]
    matches = (
        peers[np.arange(len(w))[:, None, None], peers]
        == np.arange(n)[None, :, None, None]
    )
    if np.any(matches.sum(-1) != 1):
        raise ValueError("bad matching")
    return w, peers, matches.argmax(-1)


def first(t, a, value, table):
    w, peers, slot = table
    initial = t
    i = a
    k = 0
    moves = []
    visits = []
    while t < min(initial + 6, len(w)):
        j = int(peers[t, i, k])
        other = int(slot[t, i, k])
        code = int(w[t, i, k])
        mirror = int(w[t, j, other])
        visits.append([t + 1, i, k, j, other, code, mirror])
        if code // 27 != value:
            raise ValueError("lost path")
        if code // 9 % 3 != 1:
            return None
        if code // 3 % 3 != value:
            if code % 3 != value or code // 3 % 3 != 1:
                raise ValueError("unmatched crossing")
            moves.append([t + 1, i, j])
            i, k = j, other
            if i == a:
                return moves, visits
        k += 1
        if k == 3:
            t += 1
            k = 0
            if not moves:
                return None
    return None


def compare(info, tape):
    table = contacts(info, tape)
    w = table[0]
    faces = np.array(info["faces"])
    chart = travel.geometry.chart(faces)
    chord = travel.chords(chart.xyz[faces])
    top = None
    count = eligible = 0
    for t in range(2, len(w)):
        for a in np.flatnonzero(w[t - 1, :, -1] // 3 % 3 != 1).tolist():
            value = int(w[t - 1, a, -1] // 3 % 3)
            result = first(t, a, value, table)
            if not result:
                continue
            count += 1
            moves, visits = result
            span = moves[-1][0] - t
            choices = [chord[a, h] for _, h, _ in moves[1:]]
            j = int(np.argmax(choices))
            c = float(choices[j])
            if c == 0:
                continue
            eligible += 1
            ratio = c / span
            if top is None or ratio > top["ratio"]:
                top = dict(
                    start=t,
                    anchor=a,
                    value=value,
                    moves=moves,
                    contacts=visits,
                    at=j + 1,
                    far=moves[j + 1][1],
                    span=span,
                    chord=c,
                    ratio=ratio,
                )
    return dict(returns=count, separated=eligible, selected=top)


def selection(root, book=BOOK):
    cases = {}
    for name, case in original.cases(root, book).items():
        sample = load(root, name, case)
        info, tape, _, _ = read.delivered(sample, 0)
        score = compare(info, tape)
        top = score["selected"]
        if top:
            score["seals"] = []
            for site in (top["anchor"], top["far"]):
                head, other, _, seal = read.delivered(sample, site)
                if (
                    head != info
                    or seal["active_sha256"] != case["seals"][0]["active_sha256"]
                ):
                    raise ValueError("receiver mismatch")
                np.testing.assert_array_equal(tape["lab"], other["lab"])
                score["seals"].append(seal)
        cases[name] = score
    eligible = [k for k, v in cases.items() if v["selected"]]
    choice = (
        max(eligible, key=lambda k: cases[k]["selected"]["ratio"]) if eligible else None
    )
    return dict(manifest=s.digest(root / "manifest.json"), choice=choice, cases=cases)


if __name__ == "__main__" and sys.argv[1] == "select":
    print(json.dumps(selection(Path(sys.argv[2])), indent=1, allow_nan=False))
