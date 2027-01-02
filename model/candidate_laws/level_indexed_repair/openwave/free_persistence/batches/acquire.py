"""Take four cleared invoices with extra journal space for a changed service."""

import ctypes as C
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
sys.path.insert(0, str(LAW))
from engine import FIELDS, Settlement, View, native, prepare  # noqa: E402


def alternative(only_zero=False):
    # Only the charge at balance two differs. Keep the official source untouched.
    source = (LAW / "service.c").read_text()
    where = "int count=b->stock[h]-1;"
    assert source.count(where) == 1
    guard = " && b->hand[h]==0" if only_zero else ""
    source = source.replace(
        where, f"int count=b->stock[h]==2{guard} ? 2 : b->stock[h]-1;"
    )
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "control.c"
        path.write_text(source)
        lib = path.with_suffix(".so")
        subprocess.run(
            [
                "cc",
                "-std=c11",
                "-O3",
                "-Wall",
                "-Wextra",
                "-Werror",
                "-fPIC",
                "-shared",
                str(path),
                "-o",
                str(lib),
            ],
            check=True,
        )
        control = C.CDLL(str(lib))
        control.advance.argtypes = native().advance.argtypes
        control.advance.restype = native().advance.restype
    return control


def trial(lib, initial, u, door, amounts, reverse):
    b = Settlement(initial)
    # Empty-start allocation predicts no issues. Replace all book capacities
    # before any external grant, independently of either expected receipt.
    width = 128
    b.start = width * np.arange(b.a.sink + 2, dtype=np.int64)
    b.tape = np.zeros(b.start[-1], dtype=np.uint8)
    b.front = np.zeros((2, width), dtype=np.int64)
    b.hand[u] = door
    view = View(*(getattr(b, k).ctypes.data for k in FIELDS))
    for grant in amounts:
        b.stock[u] += grant
        b.progress[1] = 0
        code = lib.advance(C.byref(view), b.a.sink, b.a.bea, width, reverse, 128)
        assert code == 0 and b.settled
    assert b.stock.sum() == sum(amounts)
    return {
        j: b.words(j).tobytes().hex() for j in range(38) if b.debit[j] + b.credit[j]
    }


def acquire():
    records, hand = [], []
    services = native(), alternative(), alternative(True)
    for flip in (False, True):
        a = prepare(0, placement=1, seed=5007, stock=4, reverse_priority=flip)
        assert a.sink == 40 and np.flatnonzero(a.active).tolist() == list(range(38))
        empty = replace(a, stock=np.zeros_like(a.stock))
        for u, d in product(range(38), range(3)):
            for changed, lib in enumerate(services):
                for amounts in ((4,), (2, 2), (3,), (3, 1)):
                    args = lib, empty, u, d, amounts
                    pages = trial(*args, False)
                    assert pages == trial(*args, True)
                    (hand if changed == 2 else records).append(
                        [flip, u, d, changed, amounts, pages]
                    )
    return records, hand


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    for file, rows in zip(("books.json.gz", "hand.json.gz"), acquire(), strict=True):
        raw = json.dumps(rows, separators=(",", ":")).encode()
        path = HERE / file
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert raw == decompress(path.read_bytes())
        print(file, sha256(raw).hexdigest())
