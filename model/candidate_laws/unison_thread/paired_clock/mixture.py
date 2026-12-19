"""Blind to the index at version 70, decompose the later answers at seal."""

from itertools import product
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import json
import sys

import numpy as np
from . import local, relay, receipt, settle as s

BOOK = {
    f"{i}-{bits}": s.BOOK["L2-pp"]
    for i in range(1, 9)
    for bits in map("".join, product("01", repeat=3))
}


def pin():
    return dict(
        **local.pin(),
        mixture=s.digest(s.HERE / "MIXTURE_PLAN.md"),
        controls=s.digest(s.HERE / "local.json"),
    )


def one(job):
    return relay.one(job, renew=int(job[2][0]))


if __name__ == "__main__" and sys.argv[1] == "run":
    s.repeat.generate(*map(Path, sys.argv[2:]), BOOK, pin(), task=one)


def forecast(root, calibration):
    # No 71 measurements or remote panel identifier. Read the calibration
    # table for the registered eight-member equal mixture.
    values = [calibration[k] for k in local.BOOK]
    if any(v["root"] != root for v in values):
        raise ValueError("unregistered local prefix")
    return sum(v["probability"] for v in values) / len(values)


def check(job):
    i, earlier, dest = job
    name = f"renew-{i}"
    setting = local.read(name, earlier)
    info, tape, y, w, snap = setting
    calibration = json.loads((s.HERE / "local.json").read_bytes())["cases"]
    pairs = s.layout(2)[0]
    address = {tuple(p): k for k, p in enumerate(pairs)}
    out = {}
    for key in BOOK:
        if int(key[0]) != i:
            continue
        head, m, sign, words, v = local.read(key, dest, book=BOOK, plan=pin)
        prediction = forecast(v[70, 247].tobytes().hex(), calibration)
        if prediction != 5 / 64:
            raise ValueError("changed forecast")
        for a, b in ((v[:71], snap[:71]), (sign[:70], y[:70]), (words[:70], w[:70])):
            np.testing.assert_array_equal(a, b, strict=True)
        for col in tape:
            np.testing.assert_array_equal(tape[col][:70], m[col][:70], strict=True)
        for col in ("ballots", "initial_loads", "neighbors"):
            if info[col] != head[col]:
                raise ValueError("different start")
        # No change to the order determined by the earlier electrical readings.
        np.testing.assert_array_equal(m["lab"][70], tape["lab"][70])
        bits = key[2:]
        a, b = tape["lo"][70], tape["hi"][70]
        flip = np.zeros(len(a), bool)
        for edge, digit in zip(relay.EDGES, bits, strict=True):
            e = address[edge]
            flip[e] = (a[e] < b[e]) != bool(int(digit))
        np.testing.assert_array_equal(m["lo"][70], np.where(flip, b, a))
        np.testing.assert_array_equal(m["hi"][70], np.where(flip, a, b))
        slots = m["lab"][70]
        if slots[247].tolist() != [246, 244, 245] or words[70, 247, 0] != 40:
            raise ValueError("first partner")
        partner = slots[244].tolist().index(247)
        other = int(words[70, 244, partner])
        own = int(words[70, 247, 1])
        hit = own == 52
        if hit != (other == 68) or hit != (i in (1, 2, 3, 4, 7) and bits == "011"):
            raise ValueError("unexpected arrival", key)
        out[key] = [own, other]
    return out


def report(earlier, dest):
    prior = json.loads((s.HERE / "local.json").read_bytes())
    if json.loads((earlier / "manifest.json").read_bytes()) != prior["manifest"]:
        raise ValueError("wrong preparation")
    receipt.manifest(dest, book=BOOK, pin=pin)
    with ProcessPoolExecutor(max_workers=4) as pool:
        rows = {
            k: v
            for group in pool.map(check, [(i, earlier, dest) for i in range(1, 9)])
            for k, v in group.items()
        }
    root = prior["cases"]["renew-1"]["root"]
    return dict(
        manifest=json.loads((dest / "manifest.json").read_bytes()),
        root=root,
        prediction=forecast(root, prior["cases"]),
        hits=[k for k, v in rows.items() if v[0] == 52],
        words=rows,
    )


if __name__ == "__main__" and sys.argv[1] == "read":
    print(
        json.dumps(
            report(*map(Path, sys.argv[2:])), separators=(",", ":"), allow_nan=False
        )
    )
