"""Keep one native bank for 176,454 launches, from the first crossing to the third."""

from dataclasses import replace
import ctypes as ct
import gzip
import json
from pathlib import Path
from runpy import run_path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
GUIDE = HERE.parents[2]
ENDPOINTS = (1706436, 1794662, 1882889)


def capture():
    lab = run_path(str(GUIDE / "opposite_attachment/acquire.py"))
    old = run_path(str(GUIDE / "opposite_attachment/read.py"))
    g = lab["BASE"]
    d = old["F"]["books"](202)
    _, active = old["setup"](d, 21, True)
    initial = d["hands"].copy() + [0]
    old["counted"](d, 21, active, initial, ENDPOINTS[0] - 1)
    mesh = g["prepare"](202, placement=1)
    sites = d["sites"]
    source, watch, motor = [sites[j] for j in (21, 9, 8)]
    hand = np.zeros_like(mesh.hand)
    hand[sites] = initial[:-1]
    hand[motor] = list(mesh.near[motor]).index(watch)
    workers = np.zeros_like(mesh.mask)
    workers[[sites[i] for i in active]] = 1
    opening = workers.astype(np.int32)
    assert not any(workers[u] for u in mesh.near[motor])
    shots = ENDPOINTS[-1] - ENDPOINTS[0] + 1
    # These quantities allocate bytes only. Each issued job must still pay.
    _, counts = old["counted"](d, 21, active, initial.copy(), shots)
    work = sum(sum(row) for row in counts)
    cap = np.zeros_like(mesh.stock, dtype=np.int64)
    for j in active:
        u = sites[j]
        for door, n in enumerate(counts[j]):
            cap[u] += n
            cap[mesh.near[u, door]] += n
    out = {}
    roster = set()
    with TemporaryDirectory() as tmp:
        library = Path(tmp) / "continuous.so"
        subprocess.run(
            [
                "cc",
                "-std=c11",
                "-O3",
                "-fPIC",
                "-Wall",
                "-Wextra",
                "-Werror",
                "-shared",
                "-I",
                str(GUIDE.parents[2]),
                str(HERE / "continuous.c"),
                "-o",
                str(library),
            ],
            check=True,
        )
        run = ct.CDLL(str(library)).campaign
        integer, pointer = ct.c_int, ct.c_void_p
        run.argtypes = [
            ct.POINTER(g["View"]),
            integer,
            integer,
            integer,
            pointer,
            *[integer] * 6,
            pointer,
            integer,
        ]
        for waits in (-1, 0, 3, 4):
            budget = work + 3 * waits * shots + 3 if waits >= 0 else 0
            stock = opening.copy()
            stock[motor] = int(waits >= 0)
            b = g["Settlement"](
                replace(mesh, stock=stock, hand=hand, mask=np.zeros_like(mesh.mask))
            )
            capacity = cap.copy()
            capacity[motor] += budget
            rounds, tail = divmod(budget, 3)
            for k in range(3):
                v = mesh.near[motor, (hand[motor] + k) % 3]
                capacity[v] += rounds + int(k < tail)
            assert not capacity[0] and not capacity[mesh.bea]
            b.start = np.r_[np.int64(0), np.cumsum(capacity)]
            b.tape = np.zeros(int(b.start[-1]), np.uint8)
            view = g["View"](*(getattr(b, k).ctypes.data for k in g["FIELDS"]))
            hits = np.zeros(3, np.int32)
            n = run(
                ct.byref(view),
                mesh.sink,
                mesh.bea,
                b.front.shape[1],
                workers.ctypes.data,
                source,
                watch,
                motor,
                waits,
                shots,
                budget,
                hits.ctypes.data,
                len(hits),
            )
            assert n == 3 and tuple(hits + ENDPOINTS[0]) == ENDPOINTS
            assert (
                np.array_equal(b.credit + b.debit, capacity)
                and (b.stock[workers != 0] == 1).all()
            )
            assert int(b.stock.sum()) == int(stock.sum()) + budget + shots
            words = {
                str(int(u)): b.words(int(u)).tobytes().hex()
                for u in np.flatnonzero(capacity)
            }
            roster.update(map(int, words))
            out[str(waits)] = dict(hits=(hits + ENDPOINTS[0]).tolist(), books=words)
    return dict(
        runs=out,
        chart={u: [mesh.near[u].tolist(), mesh.priority[u].tolist()] for u in roster},
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions; --record creates a missing archive.")
    path = HERE / "books.json.gz"
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("All four continuous native campaigns reproduced.")
