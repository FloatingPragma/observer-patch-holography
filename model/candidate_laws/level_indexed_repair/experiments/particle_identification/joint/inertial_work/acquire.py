"""Measure signed targets after two directional packets with matched funding."""

import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
READY = HERE.parent / "target_sign/transport/interference/retained/readiness"
R = runpy.run_path(str(READY / "acquire.py"))
OLD, LAB, post, cut = (R[k] for k in ("OLD", "LAB", "post", "cut"))
A, B, T, Z = (R[k] for k in ("A", "B", "T", "Z"))
PROGRAMS = ("00", "A0", "B0", "AA", "BB", "AB", "BA", "TT")


def read(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def exposure(bank, ids, reporters, program):
    child = post(bank, ids, [])
    words, cuts = [], []
    for name in program:
        source = {"0": Z, "A": A, "B": B, "T": T}[name]
        grants = [T] * 3 + [Z] * 6 if name == "T" else [source] * 9
        child = post(child, ids, grants)
        before = LAB["counts"](child)
        if name in ("A", "B"):
            assert R["allow"](child, ids, source, 9) == [0] * 9
        words.append(LAB["delta"](child, before))
        cuts.append(cut(child, ids, reporters))
    before = LAB["counts"](child)
    status = R["allow"](child, ids, T, 8)
    assert status[-1] == 8 and status == sorted(status)
    return dict(
        words=words,
        cuts=cuts,
        release=LAB["delta"](child, before),
        cleared=cut(child, ids, reporters),
    )


def acquire(width):
    reporters = read(R["PI"] / "joint/recurring_charge/books.json.gz")["reporters"]
    originals = read(READY / "books.json.gz")
    results = []
    for priority, archive in enumerate(originals):
        bare, ids, roster = LAB["apparatus"](width, priority, False, reporters)
        assert roster == archive["roster"]
        targets = {}
        for sign in (-1, 0, 1):
            bank, _ = OLD["prepare"](bare, ids, reporters, "live", sign)
            bank = post(bank, ids, [A] * 3)
            assert R["allow"](bank, ids, A, 3) == [0] * 3
            bank = post(bank, ids, [T] * 3 + [Z] * 3)
            before = LAB["counts"](bank)
            R["allow"](bank, ids, T, 16)
            prior = archive["cases"][f"live/{sign}/3"]
            assert LAB["delta"](bank, before) == prior["spent"]
            assert cut(bank, ids, reporters) == prior["cuts"][0]
            targets[str(sign)] = {
                s: exposure(bank, ids, reporters, s) for s in PROGRAMS
            }
        results.append(dict(roster=roster, targets=targets))
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    records = acquire(5)
    assert records == acquire(9)
    out = HERE / "books.json.gz"
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not out.exists():
        with out.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print("48 native histories reproduced at collars five and nine.")
