"""Measure outstanding payments before each entrance on the unchanged service kernel."""

from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
import subprocess
import ctypes as C
from gzip import decompress
from hashlib import sha256
import json
from dataclasses import replace

import numpy as np

HERE = Path(__file__).resolve().parent
THREE = HERE.parents[2] / "experiments/tidal_shape/reply_area/three"
ACQ = run_path(str(THREE / "acquire.py"))
from engine import FIELDS, View, native  # noqa: E402

# A small loop around the loaded engine function. The service code is unchanged.
SOURCE = r"""
#include "service.c"
typedef int (*run_t)(Bank *, int, int, int, int, int64_t);
int watch(run_t run, Bank *bank, int n, int bea, int width, int reverse,
          const int32_t *id, int j, int32_t *out, int cap) {
    const int64_t *arrivals = &bank->sent[3*id[TEST_WORKERS] + j];
    while (bank->progress[1] < 2) {
        int old = 0;
        for (int j = 0; j < TEST_WORKERS; ++j) old += bank->stock[id[j]]-1;
        int64_t before = *arrivals;
        int err = run(bank, n, bea, width, reverse, 1);
        if (err) return err;
        if (*arrivals != before) {
            if (before >= cap || *arrivals != before+1) return -1;
            out[before] = old;
        }
    }
    return *arrivals == cap ? 0 : -2;
}
"""


def compile_watcher(workers=12):
    with TemporaryDirectory() as folder:
        path = Path(folder) / "watch.so"
        subprocess.run(
            [
                "cc",
                "-I",
                THREE.parents[3],
                f"-DTEST_WORKERS={workers}",
                "-std=c11",
                "-O2",
                "-fPIC",
                "-shared",
                "-x",
                "c",
                "-",
                "-o",
                path,
            ],
            input=SOURCE,
            text=True,
            check=True,
        )
        lib = C.CDLL(str(path))
    p, i = C.c_void_p, C.c_int
    lib.watch.argtypes = [p, p, i, i, i, i, p, i, p, i]
    return lib


def test(lib, row, reverse):
    inlet = row.get("inlet", 7)
    a, ids = ACQ["setup"](
        row["level"],
        row["priority"],
        row["kind"],
        row["sites"][12:] if "inlet" in row else None,
        seed=row.get("seed", 1477),
    )
    if inlet == 10:
        stock = a.stock.copy()
        stock[ids[-1]] = 2000001
        a = replace(a, stock=stock)
    assert ids == row["sites"]
    assert (
        a.near[ids].tolist() == row["doors"]
        and a.priority[ids].tolist() == row["incoming"]
    )
    assert (
        a.stock[ids].tolist() == row["stock"] and a.hand[ids].tolist() == row["first"]
    )
    bank = ACQ["Settlement"](a)
    view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
    j = a.near[ids[12]].tolist().index(ids[inlet])
    sent = bank.sent[ids[12], j : j + 1]
    n = bytes.fromhex(row["words"][inlet]).count(
        3 + row["incoming"][inlet].index(ids[12])
    )
    old = np.full(n, -1, np.int32)
    tag = np.array(ids, np.int32)
    assert not lib.watch(
        native().advance,
        C.byref(view),
        a.sink,
        a.bea,
        bank.front.shape[1],
        reverse,
        tag.ctypes.data,
        j,
        old.ctypes.data,
        n,
    )
    assert bank.settled and (old >= 0).all()
    bank.advance(0)
    assert [bank.words(i).tobytes().hex() for i in ids] == row["words"]
    assert sent[0] == n
    return old


def main():
    raw = (THREE / "books.json.gz").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "4645899efee68908c465c866411e183e7ccc843b5b8af90556201440b6e9986d"
    )
    lib = compile_watcher()
    cases = set()
    for row in json.loads(decompress(raw)):
        if row["kind"] == "work":
            continue
        cases.add((row["level"], row["priority"], row["kind"]))
        old = test(lib, row, False)
        assert np.array_equal(old, test(lib, row, True))
        bad = [(int(i + 1), int(old[i])) for i in np.flatnonzero(old)]
        print(row["kind"], row["level"], row["priority"], len(old), bad, flush=True)
        if row["kind"] == "long":
            assert len(old) == (19173 if row["level"] == 2 else 19172)
            assert not bad and not old[512:12622].any()
        else:
            assert len(old) == 3346 and bad == (
                [(597, 1), (1113, 1)] if row["level"] == 202 else []
            )

    assert len(cases) == 8
    for row in json.loads(decompress((HERE / "inlets.gz").read_bytes())):
        old = test(lib, row, False)
        assert np.array_equal(old, test(lib, row, True))
        print(
            "New source",
            row["inlet"],
            row["priority"],
            len(old),
            int(old.sum()),
            flush=True,
        )
        assert not old.any()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
