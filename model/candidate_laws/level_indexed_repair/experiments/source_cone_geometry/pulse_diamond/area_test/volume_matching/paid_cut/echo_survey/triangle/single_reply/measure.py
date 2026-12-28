"""Native single-packet challenge and reply with the triangle's original funding."""

import argparse
import ctypes as C
from dataclasses import replace
import gzip
from itertools import permutations
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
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


def apparatus(header=HERE / "single_tags.h"):
    src = (LAW / "service.c").read_text()
    subs = [
        ("} Bank;", "} Bank;\n" + header.read_text(), 1),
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
    for old, new, count in subs:
        assert src.count(old) == count, (
            "Recheck the packet adapter against current native service."
        )
        src = src.replace(old, new)
    with TemporaryDirectory() as tmp:
        f = Path(tmp) / "service.c"
        dll = Path(tmp) / "single.so"
        f.write_text(src)
        subprocess.run(
            [
                "cc",
                "-std=c11",
                "-Wall",
                "-Wextra",
                "-Werror",
                "-O3",
                "-shared",
                "-fPIC",
                str(f),
                "-o",
                str(dll),
            ],
            check=True,
        )
        lib = C.CDLL(str(dll))
    lib.instrument.argtypes = [C.c_int, C.c_int, C.c_int, C.c_int64]
    lib.instrument.restype = None
    lib.advance.argtypes = [
        C.POINTER(View),
        C.c_int,
        C.c_int,
        C.c_int,
        C.c_int,
        C.c_int64,
    ]
    return lib


def operate(lib, clear, h, k, cuts=CUTS):
    trial = reserve(clear, [u for batch in BATCHES for u in batch])
    if h is None:
        lib.instrument(-1, -1, -1, -1)
    else:
        entry, _, payer = cuts[h]
        lib.instrument(h, k, payer, entry)
    stops = []
    view = View(*(getattr(trial, name).ctypes.data for name in FIELDS))
    for batch in BATCHES:
        advance_reserved(trial, batch, limit=0)
        assert (
            lib.advance(
                C.byref(view), trial.a.sink, trial.a.bea, trial.front.shape[1], 0, -1
            )
            == 0
        )
        assert trial.settled
        stops.append(
            {
                u: [int(trial.debit[u] + trial.credit[u]), int(trial.credit[u])]
                for u in (*cuts, k)
                if u is not None
            }
        )
    return dict(words=paid_words(clear, trial), stops=stops)


def run():
    raw = load(CUT / "nested_sources/books-202-1501.json.gz")
    prev = load(HERE.parent / "signals.json.gz")
    a = prepare(202, seed=1501, stock=4, reverse_priority=True)
    bank = Settlement(replace(a, mask=np.zeros_like(a.mask))).advance()
    lib = apparatus()
    out = {}
    for m in (10, 11):
        clear = settle(bank, grants(m, raw["sourcePairs"], "location"))
        old = book(raw["modes"]["location"]["runs"][str(m)]["words"])
        assert book(paid_words(bank, clear)) == {
            u: bytes(w & 7 for w in r) for u, r in old.items()
        }
        base = book(prev[f"{m}/blank"]["words"])
        for h, k in [
            (None, None),
            *permutations(CUTS, 2),
            *((u, int(clear.near[u, 2])) for u in CUTS),
        ]:
            trial = operate(lib, clear, h, k)
            words = book(trial["words"])
            assert words.keys() == base.keys() and all(
                bytes(w & 7 for w in r) == base[u] for u, r in words.items()
            )
            assert all(
                [r[u] for u in CUTS] == [s[str(u)] for u in CUTS]
                for r, s in zip(
                    trial["stops"], prev[f"{m}/blank"]["stops"], strict=True
                )
            )
            key = f"{m}/{h}/{k}" if h is not None else f"{m}/blank"
            out[key] = trial
        print(m, "ten native trials", flush=True)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    data = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "signals.json.gz"
    if args.record:
        p.write_bytes(gzip.compress(data, mtime=0))
    else:
        assert data == gzip.decompress(p.read_bytes())
