"""Measure local refusal prices, separate cleared paths and a six-date pulse test."""

from copy import deepcopy
import ctypes
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[5]))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement, prepare, native, FIELDS, View  # noqa: E402

P = run_path(str(HERE / "read.py"))
W = P["W"]


def cut(b):
    return (b.credit[:38] + b.debit[:38]).tolist()


def books(b, pos):
    return [b.words(u)[j:].tobytes().hex() for u, j in enumerate(pos)]


def cleared(parent, grants, reverse):
    b = reserve(parent, grants)
    pages = []
    for v in grants:
        pos = cut(b)
        advance_reserved(b, [v], reverse=reverse)
        assert b.settled and b.stock[:38].tolist() == [1] * 38
        pages.append(books(b, pos))
    assert not b.remaining
    return b, pages


def purchase(b, u, target=None):
    """Others wait. Request a payment until the target receives, or buy a full turn."""
    start = cut(b)
    v = View(*(getattr(b, k).ctypes.data for k in FIELDS))
    request = np.array([u], dtype=np.int32)

    def ask():
        return native().mounted(
            ctypes.byref(v), b.a.sink, b.a.bea, b.front.shape[1], request.ctypes.data, 1
        )

    grants = []
    for _ in range(3):
        status = ask()
        assert status in (0, 8)
        if status == 8:
            advance_reserved(b, [u], limit=0)
            assert ask() == 0
        grants.append(int(status == 8))
        if target is not None and cut(b)[target] > start[target]:
            break
    assert ask() == 8
    return grants, books(b, start)


def release(parent, n, t, reverse, encode):
    b = reserve(parent, {0: n, 1: n, W: 3 if t else 0})
    start = cut(b)
    local = position = None
    if t:
        goal = int(b.credit[W]) + t
        advance_reserved(b, {0: n, 1: n}, limit=0)
        while b.credit[W] < goal:
            assert not b.settled
            advance_reserved(b, limit=1, reverse=reverse)
        assert b.credit[W] == goal
        position = [i - j for i, j in zip(cut(b), start, strict=True)]
        local = purchase(deepcopy(b), W)
        advance_reserved(b, {W: 3}, reverse=reverse)
    else:
        advance_reserved(b, {0: n, 1: n}, reverse=reverse)
    assert b.settled and not b.remaining and b.stock[:38].tolist() == [1] * 38
    assert b.stock[b.a.sink] - parent.stock[b.a.sink] == 2 * n + 3 * bool(t)
    return position, local, encode(books(b, start))


def acquire():
    rows = []
    words = {}

    def encode(books):
        return [words.setdefault(w, len(words)) for w in books]

    def trial(initial, prep, rev):
        b, setup = cleared(initial, prep, rev)
        jobs = [purchase(reserve(b, {u: 3}), u, v) for u, v in P["JOBS"]]
        paths = [cleared(b, seq, rev)[1] for seq in ((22,), (28,), (W, W, W))]
        tests = [release(b, n, t, rev, encode) for n in P["SIZES"] for t in P["DATES"]]
        return setup, jobs, paths, tests

    for flip in (False, True):
        bank = Settlement(
            prepare(0, placement=1, seed=5007, stock=4, reverse_priority=flip)
        ).advance()
        for prep in P["PREPS"]:
            report = trial(bank, prep, False)
            assert trial(bank, prep, True) == report
            rows.append([flip, prep, *report])
        print("Priority", flip, len(rows), "cumulative paired preparations", flush=True)
    return json.dumps([list(words), rows], separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. --record creates an absent archive.")
    raw = acquire()
    target = HERE / "books.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as stream:
            stream.write(compress(raw, mtime=0))
    assert raw == decompress(target.read_bytes())
    print("Decompressed SHA-256", sha256(raw).hexdigest())
