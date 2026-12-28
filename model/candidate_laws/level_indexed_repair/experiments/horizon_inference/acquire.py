"""Reacquire late home queries and remote answers through the ordinary native service."""

import argparse
from collections import Counter
from contextlib import ExitStack
import ctypes
from dataclasses import replace
from functools import cache
import gzip
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
sys.path[:0] = [str(HERE), str(LAW)]
from path import program
import continuation
import engine


@cache
def reporter():
    source = (LAW / "service.c").read_text()
    declaration = "static int take(Bank *b"
    hook = "    for (int k=0; k<10; k++) if (!in[k]) in[k]=out[k];"
    assert source.count(declaration) == source.count(hook) == 1
    fields = """
static int target, launch, delay, first;
void configure(int site, int credit, int wait) {
    target=site; launch=credit; delay=wait; first=0;
}
"""
    action = """
    if (v==0 && j==launch) b->mask[v]|=8;
    if (v==target && (b->mask[v]&8)) {
        if (!first) first=(int)j;
        if (delay>=0 && j-first>=delay) b->mask[v]|=16;
    }
"""
    with TemporaryDirectory() as folder:
        file = Path(folder) / "reporter.c"
        lib = Path(folder) / "reporter.so"
        file.write_text(
            source.replace(declaration, fields + declaration).replace(
                hook, action + hook
            )
        )
        subprocess.run(
            [
                "cc",
                "-std=c11",
                "-O3",
                "-Wall",
                "-Wextra",
                "-Werror",
                "-shared",
                "-fPIC",
                str(LAW / "rotor.c"),
                str(file),
                "-o",
                str(lib),
            ],
            check=True,
        )
        reader = ctypes.CDLL(str(lib))
    reader.advance.argtypes = engine.native().advance.argtypes
    reader.configure.argtypes = [ctypes.c_int] * 3
    return reader


def acquire(level):
    opening = engine.prepare(level, stock=1, seed=1477, placement=1)
    opening = replace(opening, mask=opening.mask & np.uint8(7))
    base = engine.Settlement(opening).advance()
    near, hand = opening.near.tolist(), base.hand.tolist()
    steps, plan = program(near, hand, opening.sink)
    budget = Counter({0: 1})
    for u, _, v in steps[:-1]:
        if v == opening.sink:
            budget[u] += 1
    assert steps[-1][2] == opening.sink
    rows = {}
    wire = [bytearray() for _ in near]
    priority = opening.priority.tolist()
    for u, s, v in steps:
        wire[u].append(s)
        if v != opening.sink:
            wire[v].append(3 + priority[v].index(u))
    outlets, sides = np.nonzero(
        (opening.near == opening.sink) & opening.active[:, None]
    )
    for arm, delay in (("prompt", 0), ("wait", plan["targetDegree"]), ("silent", -1)):
        bank = continuation.reserve(base, budget)
        reader = reporter()
        reader.configure(plan["target"], plan["launch"], delay)
        last = bank.sent[outlets, sides].copy()
        next_source = 0
        with ExitStack() as stack:
            for mod in (continuation, engine):
                stack.enter_context(patch.object(mod, "native", return_value=reader))
            for _ in range(sum(budget.values())):
                continuation.advance_reserved(bank, [next_source])
                current = bank.sent[outlets, sides]
                changed = np.flatnonzero(current != last)
                assert len(changed) == 1 and current[changed[0]] == last[changed[0]] + 1
                next_source = int(outlets[changed[0]])
                last = current.copy()
        assert not bank.remaining and bank.settled
        for h in range(opening.sink):
            if opening.active[h]:
                assert (bank.words(h) & 7).tobytes() == wire[h]
        rows[arm] = [bank.words(h).tobytes().hex() for h in (0, plan["target"])]
    return dict(
        level=level,
        receiver=0,
        receiverAddress=opening.address(0),
        targetAddress=opening.address(plan["target"]),
        sink=opening.sink,
        near=near,
        hand=hand,
        priority=priority,
        plan=plan,
        arms=rows,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for l in (0, 202):
        data = acquire(l)
        payload = json.dumps(data, separators=(",", ":")).encode()
        file = HERE / f"books-{l}.json.gz"
        if args.write:
            file.write_bytes(gzip.compress(payload, mtime=0))
        else:
            assert gzip.decompress(file.read_bytes()) == payload
        print(l, data["plan"], flush=True)
