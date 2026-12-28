"""Ask 724 two separately labeled questions on one native settlement."""

import argparse
import ctypes as C
from dataclasses import replace
import gzip
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from measure import (  # noqa:E402
    BATCHES,
    CUT,
    CUTS,
    Settlement,
    advance_reserved,
    book,
    grants,
    load,
    paid_words,
    prepare,
    reserve,
    settle,
)
from engine import FIELDS, HERE as LAW, View  # noqa:E402


def apparatus():
    src = (LAW / "service.c").read_text()
    edits = [
        ("} Bank;", "} Bank;\n" + (HERE / "dual_tags.h").read_text(), 1),
        ("int h, int v, int r) {", "int h, int v, int r, int payload) {", 1),
        ("append(b,v,3+r,b->mask[h])", "append(b,v,3+r,payload)", 1),
        (
            "int64_t j = ++b->credit[v];",
            "int64_t j = ++b->credit[v];\n    hear(b,v,h,payload);",
            1,
        ),
        ("b->mask[v] | b->mask[h]", "b->mask[v] | payload", 1),
        ("append(b,h,k,b->mask[h])", "append(b,h,k,issue(b,h,k))", 2),
        (
            "take(b,bea,width,h,v,r)",
            "take(b,bea,width,h,v,r,bits(b,h,k,b->sent[3*h+k]))",
            2,
        ),
    ]
    for old, new, n in edits:
        assert src.count(old) == n, "Recheck packet adapter against this revision."
        src = src.replace(old, new)
    with TemporaryDirectory() as tmp:
        f = Path(tmp) / "service.c"
        so = Path(tmp) / "service.so"
        f.write_text(src)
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
                str(f),
                "-o",
                str(so),
            ],
            check=True,
        )
        lib = C.CDLL(str(so))
    lib.mount.argtypes = [C.c_int]
    lib.mount.restype = None
    lib.advance.argtypes = [
        C.POINTER(View),
        C.c_int,
        C.c_int,
        C.c_int,
        C.c_int,
        C.c_int64,
    ]
    return lib


def run():
    lib = apparatus()
    parent = load(HERE.parent / "signals.json.gz")
    source = load(CUT / "nested_sources/books-202-1501.json.gz")
    a = prepare(202, seed=1501, stock=4, reverse_priority=True)
    bank = Settlement(replace(a, mask=np.zeros_like(a.mask))).advance()
    out = {}
    for m in (10, 11):
        clear = settle(bank, grants(m, source["sourcePairs"], "location"))
        old = book(source["modes"]["location"]["runs"][str(m)]["words"])
        assert book(paid_words(bank, clear)) == {
            k: bytes(w & 7 for w in row) for k, row in old.items()
        }
        for flags in (0, 1, 2, 3):
            lib.mount(flags)
            trial = reserve(clear, [u for batch in BATCHES for u in batch])
            view = View(*(getattr(trial, k).ctypes.data for k in FIELDS))
            for s, batch in enumerate(BATCHES):
                advance_reserved(trial, batch, limit=0)
                assert (
                    lib.advance(
                        C.byref(view),
                        trial.a.sink,
                        trial.a.bea,
                        trial.front.shape[1],
                        0,
                        -1,
                    )
                    == 0
                )
                assert trial.settled
                assert all(
                    [int(trial.debit[h] + trial.credit[h]), int(trial.credit[h])]
                    == parent[f"{m}/blank"]["stops"][s][str(h)]
                    for h in CUTS
                )
            words = book(paid_words(clear, trial))
            separate = [book(parent[f"{m}/{h}/724"]["words"]) for h in (312, 444)]
            assert words.keys() == separate[0].keys() == separate[1].keys()
            for h, row in words.items():
                assert all(
                    (a & 7) == (b & 7) == (w & 7)
                    and (w >> 3)
                    == (
                        (a >> 3 if flags & 1 else 0)
                        | ((b >> 3) << 2 if flags & 2 else 0)
                    )
                    for w, a, b in zip(row, separate[0][h], separate[1][h], strict=True)
                )
            # Full-book matching above; export only the three parties' records.
            out[f"{m}/{flags}"] = {str(h): words[h].hex() for h in CUTS}
        print(m, "four native trials", flush=True)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    data = json.dumps(run(), separators=(",", ":"), sort_keys=True).encode()
    p = HERE / "books.json.gz"
    if args.record:
        p.write_bytes(gzip.compress(data, mtime=0))
    else:
        assert data == gzip.decompress(p.read_bytes())
