"""Put a passive label on one paid door ordinal at 434, without arming later issues."""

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
sys.path.insert(0, str(HERE.parents[3]))
from read import CUT, MATERIAL, after_source, book, incidence, load  # noqa: E402

sys.path.insert(0, str(CUT))
from acquire import (  # noqa: E402
    Settlement,
    advance_reserved,
    grants,
    paid_words,
    prepare,
    reserve,
    settle,
)  # noqa: E402
from engine import FIELDS, HERE as LAW, View  # noqa: E402


def ticket_meter():
    # Native service and its send/receive order stay intact. Make the payload
    # an explicit argument of take so a one-packet tag never arms the sender.
    src = (LAW / "service.c").read_text()
    instrument = """
static int door=-1, length=1, reversed=0;
static int64_t ordinal=-1;
void select_ticket(int side, int64_t number) {door=side; ordinal=number;}
void select_train(int count, int reverse) {length=count; reversed=reverse;}
static int second_door=-1, second_length=0;
static int64_t second_start=-1;
void second_train(int side, int64_t start, int count) {
    second_door=side; second_start=start; second_length=count;
}
static int packet(Bank *b,int h,int k,int64_t number) {
    int64_t i=number-ordinal;
    int64_t j=number-second_start;
    int payload=b->mask[h];
    if (h!=434) return payload;
    if (k==door && i>=0 && i<length)
        payload |= 1 << (reversed ? length-1-i : i);
    if (k==second_door && j>=0 && j<second_length)
        payload |= 1 << (length+(reversed ? second_length-1-j : j));
    return payload;
}
"""
    substitutions = [
        ("} Bank;", "} Bank;\n" + instrument, 1),
        ("int h, int v, int r) {", "int h, int v, int r, int payload) {", 1),
        ("append(b,v,3+r,b->mask[h])", "append(b,v,3+r,payload)", 1),
        ("b->mask[v] | b->mask[h]", "b->mask[v] | payload", 1),
        ("append(b,h,k,b->mask[h])", "append(b,h,k,packet(b,h,k,b->sent[3*h+k]+1))", 2),
        (
            "take(b,bea,width,h,v,r)",
            "take(b,bea,width,h,v,r,packet(b,h,k,b->sent[3*h+k]))",
            2,
        ),
    ]
    for old, new, n in substitutions:
        assert src.count(old) == n, (
            "Recheck the payload adapter against the current service"
        )
        src = src.replace(old, new)
    with TemporaryDirectory() as tmp:
        f = Path(tmp) / "ticket_service.c"
        binary = Path(tmp) / "ticket.so"
        f.write_text(src)
        subprocess.run(
            [
                "cc",
                "-std=c11",
                "-Wall",
                "-Wextra",
                "-Werror",
                "-O3",
                "-fPIC",
                "-shared",
                str(f),
                "-o",
                str(binary),
            ],
            check=True,
        )
        lib = C.CDLL(str(binary))
    lib.select_ticket.argtypes = [C.c_int, C.c_int64]
    lib.select_ticket.restype = None
    lib.select_train.argtypes = [C.c_int, C.c_int]
    lib.select_train.restype = None
    lib.second_train.argtypes = [C.c_int, C.c_int64, C.c_int]
    lib.second_train.restype = None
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
    native = load(CUT / "nested_sources/books-202-1501.json.gz")
    sites = {int(h): r for h, r in native["sites"].items()}
    science = load(MATERIAL / "paired-1501.json.gz")
    opening = prepare(202, seed=1501, stock=4, reverse_priority=True)
    bank = Settlement(replace(opening, mask=np.zeros_like(opening.mask))).advance()
    lib = ticket_meter()
    starts = [26] * 11 + [144] * 10
    out = {}
    for m in (10, 11):
        clear = settle(bank, grants(m, native["sourcePairs"], "location"))
        source = book(native["modes"]["location"]["runs"][str(m)]["words"])
        assert book(paid_words(bank, clear)) == {
            h: bytes(w & 7 for w in row) for h, row in source.items()
        }
        original = book(science[str(m)]["11+10"])
        _, _, _, paid, *_ = incidence(after_source(sites, source), original)
        tickets = sorted(t for t in paid if t[0] == 434)
        for side, ordinal in [(-1, -1)] + [(s, o) for _, s, o in tickets]:
            trial = reserve(clear, starts)
            advance_reserved(trial, starts, limit=0)
            lib.select_ticket(side, ordinal)
            view = View(*(getattr(trial, k).ctypes.data for k in FIELDS))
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
            words = paid_words(clear, trial)
            observed = book(words)
            assert observed.keys() == original.keys()
            assert all(
                bytes(w & 7 for w in row) == bytes(w & 7 for w in original[h])
                for h, row in observed.items()
            )
            out[f"{m}/{side}/{ordinal}"] = words
        print(m, len(tickets), "single-issue trials plus blank", flush=True)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    data = json.dumps(run(), separators=(",", ":"), sort_keys=True).encode()
    dest = HERE / "signals.json.gz"
    if args.record:
        dest.write_bytes(gzip.compress(data, mtime=0))
    else:
        assert data == gzip.decompress(dest.read_bytes())
