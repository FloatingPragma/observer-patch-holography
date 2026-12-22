"""Keep measured hand lineages only. No simulation or private-state reads."""

import json
from pathlib import Path

import numpy as np
from ...chime import memory, sphere
from ..compass import archive
from ..one_write import ordinary, read, settle
from ..natural_return.read import follow
from .. import law

HERE = Path(__file__).parent
END = 75
A = 397
ANCHOR = "L3-1643001"
ROOTS = {
    "thread-compass-157": archive.ROOT / "manifest.json",
    "thread-one-write-162-ordinary": settle.HERE / "ordinary.json",
    "thread-one-write-162-large": settle.HERE / "large.json",
    "thread-one-write-162-fork": settle.HERE / "fork.json",
}


def cases(root):
    for name, pin in ROOTS.items():
        base = root / name
        if archive.digest(base / "manifest.json") != archive.digest(pin):
            raise ValueError("different full archive")
        data = json.loads(pin.read_bytes())
        for key, row in data["cases"].items():
            if name == "thread-compass-157" and not key.startswith("L3-"):
                continue
            yield base, key, row


def source(base, key, row):
    sample = ordinary.load(base, key, row)
    who = A if key.startswith(ANCHOR) else 0
    info, tape, hands, seal = read.delivered(sample, who)
    if seal["active_sha256"] != row["seals"][0]["active_sha256"]:
        raise ValueError("different history from anchor")
    if who == A:
        other, meters, y, s2 = read.delivered(sample, 440)
        if other != info or s2["active_sha256"] != seal["active_sha256"]:
            raise ValueError("different remote history")
        np.testing.assert_array_equal(hands, y, strict=True)
        for k in ("lo", "hi", "lab"):
            np.testing.assert_array_equal(tape[k], meters[k], strict=True)
    return info, {k: tape[k] for k in ("lo", "hi", "lab")}, hands, seal


def moves(row):
    out = []
    for t, e, i, j, _, _, w, _ in row["events"]:
        a, b, x = (w // k % 3 for k in (27, 9, 3))
        if abs(a - b) == 2:
            break
        if a != x:
            if b != 1:
                raise ValueError("broken flight")
            out.append([t, e, i, j])
    return out


def choose(cross):
    seen = {}
    for k, (_, _, i, j) in enumerate(cross):
        seen[i] = k
        if j in seen:
            return seen[j], k


def rows(info, lab, special):
    n = len(info["faces"])
    words = sphere._codes(info).reshape(n, -1, 3)
    address = [
        dict(zip(neighbors, map(int, slots), strict=True))
        for neighbors, slots in zip(
            info["neighbors"], memory.chart(info)[2], strict=True
        )
    ]
    out = []
    target = None
    released = 0
    for home, load in enumerate(info["initial_loads"]):
        if load == 1:
            continue
        item = follow(home, load - 1, words, lab, address)
        if not item:
            continue
        cross = moves(item)
        if (
            special
            and item["t"] > 55
            and item["closes"][53:56] == [A, 441, A]
            and load == 0
        ):
            if target:
                raise ValueError("ambiguous 397 hand")
            target = dict(**item, dwell=[], launch=[], reply=[], moves=cross)
        if item["t"] > END:
            continue
        released += 1
        loop = choose(cross)
        if loop is None:
            continue
        a, b = loop
        out.append(dict(**item, dwell=[], launch=[], reply=[], moves=cross, cut=[a, b]))
    if len({(r["t"], r["j"]) for r in out}) != len(out):
        raise ValueError("reused sign")
    mask = law.trigger(words)
    if not all(mask[r["j"], r["t"] - 1] for r in out):
        raise ValueError("not read")
    if special and not target:
        raise ValueError("missing 397 marker")
    return out, target, released


def clip(row):
    cross = [m for m in row["moves"] if m[0] in (54, 55)]
    ix = row["moves"].index(cross[0])
    if cross[0][2] != A or cross[-1][3] != A or len(cross) not in (4, 8):
        raise ValueError("wrong return")
    return dict(
        row,
        t=55,
        j=A,
        events=[e for e in row["events"] if e[0] <= 55],
        moves=row["moves"][: ix + len(cross)],
        cut=[ix, ix + len(cross) - 1],
    )
